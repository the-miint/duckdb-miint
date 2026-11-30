#include "ena_resolver_cache.hpp"
#include "ena_parser.hpp"
#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <unordered_set>

namespace miint {

ENAResolverCache::ENAResolverCache(size_t capacity_p) : capacity(capacity_p) {
}

bool ENAResolverCache::Get(const Key &key, std::vector<ENARunInfo> &out) {
	if (capacity == 0) {
		return false;
	}
	std::lock_guard<std::mutex> lock(m);
	auto it = map.find(key);
	if (it == map.end()) {
		return false;
	}
	// Bump to MRU
	order.erase(it->second.second);
	order.push_front(key);
	it->second.second = order.begin();
	out = it->second.first;
	return true;
}

void ENAResolverCache::Put(const Key &key, std::vector<ENARunInfo> value) {
	if (capacity == 0) {
		return;
	}
	std::lock_guard<std::mutex> lock(m);
	auto it = map.find(key);
	if (it != map.end()) {
		// Replace existing value; bump to MRU
		order.erase(it->second.second);
		order.push_front(key);
		it->second.first = std::move(value);
		it->second.second = order.begin();
		return;
	}
	// Evict LRU if at capacity
	if (map.size() >= capacity) {
		const auto &evict_key = order.back();
		map.erase(evict_key);
		order.pop_back();
	}
	order.push_front(key);
	map.emplace(key, std::make_pair(std::move(value), order.begin()));
}

size_t ENAResolverCache::Size() {
	std::lock_guard<std::mutex> lock(m);
	return map.size();
}

// ---- ResolveRunsBatch ----

// Field list we request from ENA for every batched read_run query.
// Includes run_accession plus all other columns ENARunInfoExtractor consumes, plus
// study_accession so callers can tell which input accession a returned row belongs to
// when querying by study.
static constexpr const char *BATCH_FIELDS = "run_accession,sample_accession,experiment_accession,study_accession,"
                                            "fastq_ftp,fastq_aspera,fastq_bytes,fastq_md5,library_layout,"
                                            "submitted_ftp,submitted_aspera,submitted_bytes,submitted_format";

// One batched Portal search for `batch`, all accessions of `type`: the answer's header,
// and its rows grouped by the input accession each one matches on the type's column
// (study_accession for STUDY inputs, etc.). Every input accession is a key, with no rows
// when ENA returned none for it. Rows whose key is empty or names no input are counted
// in `unmatched` and not kept.
struct BatchAnswer {
	std::vector<std::string> column_names;
	std::unordered_map<std::string, std::vector<std::vector<std::string>>> rows;
	size_t unmatched = 0;
};

static BatchAnswer SearchBatch(const ENAFetcher &fetcher, const std::vector<std::string> &batch, ENAAccessionType type,
                               const std::string &result_type, const std::string &fields) {
	BatchAnswer answer;
	for (const auto &acc : batch) {
		answer.rows[acc]; // ensure every input accession appears, even if no rows match
	}

	auto parsed = ENAParser::ParseTSV(fetcher(ENAParser::BuildSearchURLBatch(batch, type, result_type, fields)));
	answer.column_names = std::move(parsed.column_names);
	if (answer.column_names.empty()) {
		// Empty body, so no header and no rows: every input accession keeps its empty entry.
		return answer;
	}
	auto group_name = ENAParser::QueryParamForAccessionType(type);
	auto group_it = std::find(answer.column_names.begin(), answer.column_names.end(), group_name);
	if (group_it == answer.column_names.end()) {
		throw std::runtime_error("ENA batched response is missing the expected grouping column '" + group_name +
		                         "' for the requested accession type (unexpected API response or server error)");
	}
	int group_col = static_cast<int>(group_it - answer.column_names.begin());

	for (auto &row : parsed.rows) {
		auto it = answer.rows.find(ENAColumnIndexMap::Get(row, group_col));
		if (it == answer.rows.end()) {
			answer.unmatched++;
			continue;
		}
		it->second.push_back(std::move(row));
	}
	return answer;
}

// Fetch + parse + group one batch of accessions of the same type. Returns a map keyed
// by the input accession (matched against the TSV row's grouping column).
static std::unordered_map<std::string, std::vector<ENARunInfo>> FetchBatch(const ENAFetcher &fetcher,
                                                                           const std::vector<std::string> &batch,
                                                                           ENAAccessionType type,
                                                                           const std::string &prefer_format) {
	// Rows whose grouping key matches no requested accession (unexpected ENA response) are
	// dropped by SearchBatch: caching them under an unrequested key would consume a cache
	// slot and could create a false-positive hit in a future query for that accession.
	auto answer = SearchBatch(fetcher, batch, type, "read_run", BATCH_FIELDS);
	auto cols = ENAColumnIndexMap::FromHeader(answer.column_names);

	std::unordered_map<std::string, std::vector<ENARunInfo>> out;
	for (const auto &kv : answer.rows) {
		auto &acc_runs = out[kv.first];
		for (const auto &row : kv.second) {
			for (auto &info : ENARunInfoExtractor::FromTSVRow(row, cols, prefer_format)) {
				acc_runs.push_back(std::move(info));
			}
		}
	}
	return out;
}

std::unordered_map<std::string, std::vector<ENARunInfo>>
ResolveRunsBatch(const ENAFetcher &fetcher, ENAResolverCache &cache, const std::vector<std::string> &accessions,
                 const std::string &prefer_format, size_t max_batch_size) {
	std::unordered_map<std::string, std::vector<ENARunInfo>> result;
	if (max_batch_size == 0) {
		max_batch_size = 1;
	}

	// Preserve input order for callers that care, while deduping.
	std::unordered_set<std::string> seen;
	std::vector<std::string> unique_inputs;
	unique_inputs.reserve(accessions.size());
	for (const auto &acc : accessions) {
		if (seen.insert(acc).second) {
			unique_inputs.push_back(acc);
		}
	}

	// Step 1: serve cache hits; bucket misses by accession type.
	std::unordered_map<ENAAccessionType, std::vector<std::string>> by_type;
	for (const auto &acc : unique_inputs) {
		ENAResolverCache::Key key {acc, prefer_format};
		std::vector<ENARunInfo> cached;
		if (cache.Get(key, cached)) {
			result[acc] = std::move(cached);
			continue;
		}
		by_type[ENAParser::DetectAccessionType(acc)].push_back(acc);
	}

	// Step 2: fetch typed groups in batches.
	for (auto &kv : by_type) {
		if (kv.first == ENAAccessionType::UNKNOWN) {
			// UNKNOWN type: we cannot build a compound query (no known column). Fall back to
			// per-accession single-URL fetches.
			for (const auto &acc : kv.second) {
				auto url = ENAParser::BuildSearchURL(acc, "read_run", BATCH_FIELDS);
				auto tsv = fetcher(url);
				auto parsed = ENAParser::ParseTSV(tsv);
				auto cols = ENAColumnIndexMap::FromHeader(parsed.column_names);
				std::vector<ENARunInfo> acc_runs;
				for (const auto &row : parsed.rows) {
					auto row_runs = ENARunInfoExtractor::FromTSVRow(row, cols, prefer_format);
					for (auto &info : row_runs) {
						acc_runs.push_back(std::move(info));
					}
				}
				cache.Put({acc, prefer_format}, acc_runs);
				result[acc] = std::move(acc_runs);
			}
			continue;
		}

		const auto &all = kv.second;
		for (size_t start = 0; start < all.size(); start += max_batch_size) {
			size_t end = std::min(start + max_batch_size, all.size());
			std::vector<std::string> batch(all.begin() + start, all.begin() + end);
			auto batch_result = FetchBatch(fetcher, batch, kv.first, prefer_format);
			for (const auto &acc : batch) {
				auto it = batch_result.find(acc);
				auto runs = (it == batch_result.end()) ? std::vector<ENARunInfo> {} : std::move(it->second);
				cache.Put({acc, prefer_format}, runs); // negative cache when runs is empty
				result[acc] = std::move(runs);
			}
		}
	}

	return result;
}

// ---- ENAPortalRowStream ----

ENAPortalRowStream::ENAPortalRowStream(ENAFetcher fetcher_p, PerAccessionSearch per_accession_p,
                                       std::vector<std::string> accessions_p, std::string result_type_p,
                                       std::string fields_p, size_t max_batch_size_p)
    : fetcher(std::move(fetcher_p)), per_accession(std::move(per_accession_p)), accessions(std::move(accessions_p)),
      result_type(std::move(result_type_p)), fields(std::move(fields_p)), max_batch_size(max_batch_size_p) {
}

bool ENAPortalRowStream::Batchable(const std::string &accession) const {
	return result_type == "read_run" && ENAParser::DetectAccessionType(accession) == ENAAccessionType::RUN;
}

// The request's fields with run_accession appended when the caller did not ask for it:
// the batch's rows are split by it.
static std::string FieldsWithRunAccession(const std::string &fields) {
	std::istringstream stream(fields);
	for (std::string field; std::getline(stream, field, ',');) {
		if (field == "run_accession") {
			return fields;
		}
	}
	return fields + ",run_accession";
}

void ENAPortalRowStream::FetchBatchFrom(size_t start) {
	std::vector<std::string> batch;
	std::unordered_set<std::string> in_batch;
	for (size_t i = start; i < accessions.size() && batch.size() < std::max<size_t>(max_batch_size, 1); i++) {
		const auto &acc = accessions[i];
		if (Batchable(acc) && !pending.count(acc) && in_batch.insert(acc).second) {
			batch.push_back(acc);
		}
	}
	if (batch.size() < 2) {
		return; // a lone run keeps the single-accession query
	}

	auto answer = SearchBatch(fetcher, batch, ENAAccessionType::RUN, result_type, FieldsWithRunAccession(fields));
	if (answer.unmatched > 0) {
		throw std::runtime_error("ENA batched read_run response has " + std::to_string(answer.unmatched) +
		                         " row(s) whose run_accession matches no requested run (unexpected API response "
		                         "or server error)");
	}
	for (auto &kv : answer.rows) {
		pending[kv.first] = ENATSVResult {answer.column_names, std::move(kv.second)};
	}
}

bool ENAPortalRowStream::Next(ENATSVResult &out) {
	if (next_idx >= accessions.size()) {
		return false;
	}
	const auto &acc = accessions[next_idx];
	if (Batchable(acc) && !pending.count(acc)) {
		FetchBatchFrom(next_idx);
	}
	auto it = pending.find(acc);
	if (it != pending.end()) {
		out = std::move(it->second);
		pending.erase(it); // a later duplicate of this accession is searched again, as per accession
	} else {
		out = per_accession(acc);
	}
	next_idx++;
	return true;
}

} // namespace miint
