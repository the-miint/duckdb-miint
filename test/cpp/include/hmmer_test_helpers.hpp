#pragma once

// What the HMMER layer's C++ tests share: model rows, the oracles' files, the
// tolerances, and the mapping from HMMER's options to settings.
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#ifndef __EMSCRIPTEN__
#include <zlib.h>
#endif

#include "HmmerModel.hpp"
#include "HmmerProfile.hpp"
#include "HmmerSearch.hpp"

namespace miint_test {

inline miint::hmmer::TransitionsRow Transitions(float mm, float mi, float md, float im, float ii, float dm, float dd) {
	miint::hmmer::TransitionsRow t;
	t.mm = mm;
	t.mi = mi;
	t.md = md;
	t.im = im;
	t.ii = ii;
	t.dm = dm;
	t.dd = dd;
	return t;
}

// HMMER's rows <first>..<last> of a [node][value] array, node after node.
inline std::vector<float> Nodes(float *const *rows, int first, int last, int values) {
	std::vector<float> flat;
	for (int k = first; k <= last; k++) {
		flat.insert(flat.end(), rows[k], rows[k] + values);
	}
	return flat;
}

// The row read_hmm returns for <h>: its values, with each list of nodes nested
// by node.
inline miint::hmmer::ModelRow RowOf(const miint::hmmer::ProfileHmm &h) {
	using miint::hmmer::FloatList;
	using miint::hmmer::FloatLists;
	using miint::hmmer::TransitionsRow;
	const auto K = static_cast<size_t>(h.alphabet_size);
	const auto nodes = [K](const std::vector<float> &flat) {
		FloatLists lists;
		for (size_t at = 0; at < flat.size(); at += K) {
			lists.emplace_back(FloatList(flat.begin() + at, flat.begin() + at + K));
		}
		return lists;
	};
	const auto transitions = [](const miint::hmmer::NodeTransitions &n) {
		return Transitions(n.mm, n.mi, n.md, n.im, n.ii, n.dm, n.dd);
	};
	miint::hmmer::ModelRow row;
	row.hmm_name = h.name;
	row.hmm_accession = h.accession;
	row.hmm_length = h.length;
	row.alphabet = h.alphabet;
	row.max_instance_length = h.max_instance_length;
	row.gathering_threshold_sequence = h.gathering_threshold_sequence;
	row.gathering_threshold_domain = h.gathering_threshold_domain;
	row.trusted_cutoff_sequence = h.trusted_cutoff_sequence;
	row.trusted_cutoff_domain = h.trusted_cutoff_domain;
	row.noise_cutoff_sequence = h.noise_cutoff_sequence;
	row.noise_cutoff_domain = h.noise_cutoff_domain;
	row.consensus = h.consensus;
	row.msv_mu = h.msv_mu;
	row.msv_lambda = h.msv_lambda;
	row.viterbi_mu = h.viterbi_mu;
	row.viterbi_lambda = h.viterbi_lambda;
	row.forward_tau = h.forward_tau;
	row.forward_lambda = h.forward_lambda;
	row.match_emissions = nodes(h.match_emissions);
	row.insert_emissions = nodes(h.insert_emissions);
	std::vector<std::optional<TransitionsRow>> node_transitions;
	for (const auto &n : h.transitions) {
		node_transitions.emplace_back(transitions(n));
	}
	row.transitions = std::move(node_transitions);
	row.node0_insert_emissions = FloatList(h.node0_insert_emissions.begin(), h.node0_insert_emissions.end());
	row.node0_transitions = transitions(h.node0_transitions);
	if (h.composition) {
		row.composition = FloatList(h.composition->begin(), h.composition->end());
	}
	row.model_mask = h.model_mask;
	return row;
}

// <residues> probabilities that sum to exactly 1: 1/residues each for DNA's 4,
// and for amino's 20, 1/16 for the first 16 and 0 for the rest.
inline miint::hmmer::FloatList Distribution(int residues) {
	const int nonzero = residues == 20 ? 16 : residues;
	miint::hmmer::FloatList values;
	for (int x = 0; x < residues; x++) {
		values.emplace_back(x < nonzero ? 1.0f / static_cast<float>(nonzero) : 0.0f);
	}
	return values;
}

// A valid two-node model of <alphabet> (DNA, RNA or amino), with statistics and no
// cutoffs, for the tests that need a model but not HMMER's results.
inline miint::hmmer::ModelRow SmallModel(const std::string &name, const std::string &alphabet) {
	const int residues = alphabet == "amino" ? 20 : 4;
	miint::hmmer::ModelRow row;
	row.hmm_name = name;
	row.hmm_length = 2;
	row.alphabet = alphabet;
	row.consensus = alphabet == "amino" ? "AC" : "ac";
	row.msv_mu = -8.5f;
	row.msv_lambda = 0.75f;
	row.viterbi_mu = -9.25f;
	row.viterbi_lambda = 0.75f;
	row.forward_tau = -3.5f;
	row.forward_lambda = 0.75f;
	row.match_emissions = miint::hmmer::FloatLists {Distribution(residues), Distribution(residues)};
	row.insert_emissions = miint::hmmer::FloatLists {Distribution(residues), Distribution(residues)};
	row.transitions = std::vector<std::optional<miint::hmmer::TransitionsRow>> {
	    Transitions(0.75f, 0.125f, 0.125f, 0.5f, 0.5f, 0.75f, 0.25f),
	    Transitions(0.875f, 0.125f, 0.0f, 0.5f, 0.5f, 1.0f, 0.0f)};
	row.node0_insert_emissions = Distribution(residues);
	row.node0_transitions = Transitions(0.875f, 0.0625f, 0.0625f, 0.5f, 0.5f, 1.0f, 0.0f);
	return row;
}

inline std::vector<miint::hmmer::Model> Models(const std::vector<miint::hmmer::ModelRow> &rows) {
	std::vector<miint::hmmer::Model> models;
	for (const auto &row : rows) {
		models.push_back(miint::hmmer::BuildModel(row));
	}
	return models;
}

// Sets in <options> what HMMER's pipeline option <flag> sets, as hmmsearch and
// nhmmer take it (their options tables), with <value> reading its value when
// it has one. Returns false for a flag that isn't one of the pipeline's.
inline bool ApplyPipelineFlag(miint::hmmer::PipelineOptions &options, const std::string &flag,
                              const std::function<double()> &value) {
	using miint::hmmer::Cutoff;
	if (flag == "--seed") {
		options.seed = static_cast<int64_t>(value());
	} else if (flag == "-E") {
		options.max_evalue = value();
	} else if (flag == "-T") {
		options.min_bit_score = value();
	} else if (flag == "--incE") {
		options.include_max_evalue = value();
	} else if (flag == "--incT") {
		options.include_min_bit_score = value();
	} else if (flag == "--cut_ga") {
		options.cutoff = Cutoff::GATHERING;
	} else if (flag == "--cut_tc") {
		options.cutoff = Cutoff::TRUSTED;
	} else if (flag == "--cut_nc") {
		options.cutoff = Cutoff::NOISE;
	} else if (flag == "--max") {
		options.max_sensitivity = true;
	} else if (flag == "--F1") {
		options.msv_threshold = value();
	} else if (flag == "--F2") {
		options.viterbi_threshold = value();
	} else if (flag == "--F3") {
		options.forward_threshold = value();
	} else if (flag == "--nobias") {
		options.bias_filter = false;
	} else if (flag == "--nonull2") {
		options.null2 = false;
	} else {
		return false;
	}
	return true;
}

// <call> throws an exception of type E whose what() is <message>.
template <typename E>
void ExpectThrows(const std::function<void()> &call, const std::string &message) {
	try {
		call();
	} catch (const E &e) {
		CHECK(std::string(e.what()) == message);
		return;
	} catch (const std::exception &e) {
		FAIL_CHECK("expected \"" << message << "\", got: " << e.what());
		return;
	}
	FAIL_CHECK("nothing was thrown; expected \"" << message << "\"");
}

// What a search's check throws to end it, as DuckDB's interrupt check throws
// when a query is cancelled or past its deadline.
struct Stop : std::runtime_error {
	Stop() : std::runtime_error("stop") {
	}
};

// Whether this is arm64, where the compiler fuses multiply-adds in HMMER's code.
#if defined(__aarch64__) || defined(__arm64__)
inline constexpr bool kArm64 = true;
#else
inline constexpr bool kArm64 = false;
#endif

inline bool NearWithin(double actual, double expected, double arm64_tolerance) {
	return std::fabs(actual - expected) <= (kArm64 ? arm64_tolerance : 5e-7 * std::max(std::fabs(expected), 1.0));
}
// A score or a bias, in bits, or the natural log of a P-value or an E-value.
inline bool Near(double actual, double expected) {
	return NearWithin(actual, expected, 0.05);
}
// A mean posterior probability.
inline bool NearPosterior(double actual, double expected) {
	return NearWithin(actual, expected, 1e-5);
}
inline bool NearLog(double actual, double expected) {
	if (expected == 0) {
		return actual == 0;
	}
	return actual > 0 && expected > 0 && Near(std::log(actual), std::log(expected));
}

#ifndef __EMSCRIPTEN__
// The whole of a file, gzipped or not: zlib reads both. gzread returns what it
// could of a file cut short, and gzclose then fails, so its result is checked.
inline std::string ReadFile(const std::string &path) {
	gzFile in = gzopen(path.c_str(), "rb");
	REQUIRE(in != nullptr);
	std::string text;
	char buffer[1 << 16];
	int read;
	while ((read = gzread(in, buffer, sizeof(buffer))) > 0) {
		text.append(buffer, static_cast<size_t>(read));
	}
	const int closed = gzclose(in);
	REQUIRE(read == 0);
	REQUIRE(closed == Z_OK);
	return text;
}

// A file split at its // lines: each model with the lines before it, through
// its //. Text after the last // is dropped.
inline std::vector<std::string> Records(const std::string &text) {
	std::vector<std::string> records;
	size_t start = 0;
	size_t at = 0;
	while (at < text.size()) {
		size_t end = text.find('\n', at);
		end = end == std::string::npos ? text.size() : end + 1;
		if (miint::hmmer::IsModelEnd(miint::hmmer::FirstWord(std::string_view(text).substr(at, end - at)))) {
			records.push_back(text.substr(start, end - start));
			start = end;
		}
		at = end;
	}
	return records;
}

// The one model in a model file of data/hmmer/, built from read_hmm's values.
inline miint::hmmer::Model FixtureModel(const std::string &name) {
	return miint::hmmer::BuildModel(RowOf(miint::hmmer::ParseProfile(ReadFile("data/hmmer/" + name + ".hmm.gz"))));
}

inline std::vector<std::string> Lines(const std::string &text) {
	std::vector<std::string> lines;
	std::istringstream in(text);
	std::string line;
	while (std::getline(in, line)) {
		lines.push_back(line);
	}
	return lines;
}

struct Sequence {
	std::string name;
	std::string residues;
};

// A FASTA file's records: each name is its header's first word, as HMMER and
// read_fastx take it.
inline std::vector<Sequence> ReadFasta(const std::string &path) {
	std::vector<Sequence> sequences;
	for (const auto &line : Lines(ReadFile(path))) {
		if (!line.empty() && line[0] == '>') {
			sequences.push_back({line.substr(1, line.find_first_of(" \t") - 1), ""});
		} else {
			REQUIRE(!sequences.empty());
			sequences.back().residues += line;
		}
	}
	return sequences;
}

// One row of the oracle's file, field by name.
using OracleRow = std::map<std::string, std::string>;

// The rows of an oracle's file (a header line, then tab-separated rows), each
// field by its header's name.
inline std::vector<OracleRow> ReadOracle(const std::string &path) {
	std::vector<OracleRow> all;
	const std::vector<std::string> lines = Lines(ReadFile(path));
	const auto split = [](const std::string &line) {
		std::vector<std::string> fields;
		size_t start = 0;
		while (true) {
			const size_t tab = line.find('\t', start);
			fields.push_back(line.substr(start, tab == std::string::npos ? std::string::npos : tab - start));
			if (tab == std::string::npos) {
				return fields;
			}
			start = tab + 1;
		}
	};
	const std::vector<std::string> header = split(lines.at(0));
	for (size_t i = 1; i < lines.size(); i++) {
		const std::vector<std::string> fields = split(lines[i]);
		REQUIRE(fields.size() == header.size());
		OracleRow row;
		for (size_t f = 0; f < fields.size(); f++) {
			row[header[f]] = fields[f];
		}
		all.push_back(std::move(row));
	}
	return all;
}

inline double Real(const OracleRow &row, const char *field) {
	return std::stod(row.at(field));
}
inline int64_t Integer(const OracleRow &row, const char *field) {
	return std::stoll(row.at(field));
}
#endif

} // namespace miint_test
