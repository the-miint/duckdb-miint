#include "tree_function_utils.hpp"

#include "id_column_utils.hpp"
#include "tree_table_reader.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/exception/binder_exception.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/parallel/task_scheduler.hpp"
#include "duckdb/parser/keyword_helper.hpp"

#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <string_view>
#include <unordered_set>

namespace duckdb {

bool FindColumnType(const TableOrViewColumns &columns, const std::string &column, LogicalType &type) {
	for (idx_t i = 0; i < columns.names.size(); ++i) {
		if (StringUtil::CIEquals(columns.names[i], column)) {
			type = columns.types[i];
			return true;
		}
	}
	return false;
}

LogicalType TipNameType(const char *fn, const std::string &tree_table, const TableOrViewColumns &tree_columns) {
	LogicalType type;
	if (!FindColumnType(tree_columns, "name", type)) {
		throw BinderException("%s: tree table '%s' has no 'name' column", fn, tree_table);
	}
	if (!IsAllowedIdType(type)) {
		throw BinderException("%s: tip names must be %s, but they are %s; cast them", fn, AllowedIdTypeList(),
		                      type.ToString());
	}
	return type;
}

void RejectRelationAs(const char *fn, const char *role, const std::string &role_relation, const std::string &relation,
                      const char *remedy) {
	if (StringUtil::CIEquals(relation, role_relation)) {
		throw BinderException("%s: '%s' is the %s table; %s", fn, relation, role, remedy);
	}
}

void RejectTreeAs(const char *fn, const std::string &tree_table, const std::string &relation, const char *remedy) {
	RejectRelationAs(fn, "tree", tree_table, relation, remedy);
}

RelationStream::RelationStream(ClientContext &context, const char *fn, const std::string &relation,
                               const std::vector<std::pair<std::string, LogicalType>> &columns, const char *kind)
    : context(context), fn(fn), relation(relation), conn(MakeReadOnlyHelperConnection(context)) {
	std::string sql = "SELECT ";
	for (size_t i = 0; i < columns.size(); ++i) {
		sql += (i ? ", " : "") + columns[i].first;
	}
	sql += " FROM " + SQLIdentifier::ToString(relation);

	stream = SubmitStream(conn, sql);
	CheckRead();
	auto &types = stream->GetTypes();
	const std::string named = (kind ? std::string(kind) + " '" : "'") + relation + "'";
	for (size_t i = 0; i < columns.size(); ++i) {
		CheckBoundType(fn, named, columns[i].first, types[i], columns[i].second);
	}
}

void RelationStream::CheckRead() {
	if (stream->HasError()) {
		throw InvalidInputException("%s: failed to read '%s': %s", fn, relation, stream->GetError());
	}
}

unique_ptr<DataChunk> RelationStream::Next() {
	if (!stream) {
		return nullptr;
	}
	auto chunk = stream->Fetch();
	if (!chunk || chunk->size() == 0) {
		// A read that fails part-way ends the stream like a finished one; only the error tells.
		CheckRead();
		stream.reset();
		return nullptr;
	}
	context.InterruptCheck();
	return chunk;
}

void ReadRelation(ClientContext &context, const char *fn, const std::string &relation,
                  const std::vector<std::pair<std::string, LogicalType>> &columns,
                  const std::function<void(DataChunk &)> &consume, const char *kind) {
	RelationStream stream(context, fn, relation, columns, kind);
	while (auto chunk = stream.Next()) {
		consume(*chunk);
	}
}

LogicalType BindIdColumn(ClientContext &context, const char *fn, const std::string &relation, const char *kind,
                         const char *column, const std::string &values) {
	std::string entity = kind;
	entity[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(entity[0])));
	const auto columns = GetTableOrViewColumns(context, relation, entity);
	LogicalType type;
	if (!FindColumnType(columns, column, type)) {
		throw BinderException("%s: %s '%s' has no '%s' column", fn, kind, relation, column);
	}
	// Matched by text, so any id type names a tip, whatever the tree's.
	if (!IsAllowedIdType(type)) {
		throw BinderException("%s: %s must be %s, but they are %s", fn, values, AllowedIdTypeList(), type.ToString());
	}
	return type;
}

std::set<std::string> ReadIdTexts(ClientContext &context, const char *fn, const std::string &relation,
                                  const std::string &column, const LogicalType &type, const char *kind) {
	std::set<std::string> ids;
	std::vector<std::string> text;
	std::vector<bool> is_null;
	ReadRelation(
	    context, fn, relation, {{column, type}},
	    [&](DataChunk &chunk) {
		    ExtractIdColumnAsStrings(chunk, 0, type, text, is_null);
		    for (idx_t i = 0; i < chunk.size(); i++) {
			    if (!is_null[i]) {
				    ids.insert(std::move(text[i]));
			    }
		    }
	    },
	    kind);
	return ids;
}

IndexedTree ReadIndexedTree(ClientContext &context, const char *fn, const std::string &tree_table, TipMatches &tips,
                            const LogicalType &name_type, miint::LengthPolicy policy, const char *use) {
	std::unordered_set<std::string_view> keep_names;
	keep_names.reserve(tips.size());
	for (const auto &tip : tips) {
		keep_names.insert(tip.first);
	}
	IndexedTree out;
	TreeTableArrays tree;
	try {
		tree = ReadTreeArrays(context, tree_table, keep_names, name_type);
		out.index = miint::TreeIndex::Build(tree.tree.parent, tree.tree.branch_length, &tree.tree.node_ids, policy);
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: the tree '%s' cannot be %s: %s", fn, tree_table, use, e.what());
	}
	for (const auto &named : tree.named) {
		if (out.index.is_tip(named.first)) {
			auto &match = tips.at(named.second);
			match.node = named.first;
			++match.count;
		}
	}
	out.node_ids = std::move(tree.tree.node_ids);
	// The rest of the arrays are released here: the index, the ids and the matches are all
	// a caller needs.
	return out;
}

idx_t ThreadsForClaims(ClientContext &context, idx_t items, idx_t per_claim) {
	const idx_t claims = (items + per_claim - 1) / per_claim;
	const idx_t threads = TaskScheduler::GetScheduler(context).NumberOfThreads();
	return std::max<idx_t>(1, std::min(claims, threads));
}

void RequireUnambiguousTips(const char *fn, const std::string &tree_table, const TipMatches &tips, const char *who) {
	const std::string *first = nullptr;
	for (const auto &tip : tips) {
		if (tip.second.count > 1 && (!first || tip.first < *first)) {
			first = &tip.first;
		}
	}
	if (first) {
		throw InvalidInputException("%s: tip name '%s' names %d tips in the tree '%s'; %s must name exactly one tip",
		                            fn, *first, static_cast<int64_t>(tips.at(*first).count), tree_table, who);
	}
}

TreeColumns BindTree(ClientContext &context, const char *fn, const std::string &tree) {
	const auto columns = GetTableOrViewColumns(context, tree, "Tree table");
	CheckTreeColumns(columns, tree);
	TreeColumns out;
	out.name_type = TipNameType(fn, tree, columns);
	out.has_label = BindLabelColumn(fn, tree, columns);
	out.has_branch_length = HasColumn(columns, "branch_length");
	out.has_edge_id = HasColumn(columns, "edge_id");
	return out;
}

IndexedTreeRows ReadTree(ClientContext &context, const char *fn, const std::string &tree, const TreeColumns &columns,
                         bool row_values, const char *use) {
	std::vector<std::pair<std::string, LogicalType>> read {{"node_index::BIGINT", LogicalType::BIGINT},
	                                                       {"parent_index::BIGINT", LogicalType::BIGINT},
	                                                       {"name", columns.name_type}};
	const idx_t label_col = read.size();
	if (columns.has_label) {
		read.emplace_back("label", LogicalType::VARCHAR);
	}
	const idx_t length_col = read.size();
	if (row_values) {
		read.emplace_back(columns.has_branch_length ? "branch_length::DOUBLE" : "NULL::DOUBLE", LogicalType::DOUBLE);
		read.emplace_back(columns.has_edge_id ? "edge_id::BIGINT" : "NULL::BIGINT", LogicalType::BIGINT);
	}

	std::vector<int64_t> ids, parent_ids;
	std::vector<bool> has_parent;
	std::vector<std::optional<std::string>> names, labels;
	std::vector<std::optional<double>> length_values;
	std::vector<std::optional<int64_t>> edge_values;
	std::vector<std::string> name_text;
	std::vector<bool> name_null;
	ReadRelation(
	    context, fn, tree, read,
	    [&](DataChunk &chunk) {
		    UnifiedVectorFormat node_data, parent_data, label_data, length_data, edge_data;
		    chunk.data[0].ToUnifiedFormat(node_data);
		    chunk.data[1].ToUnifiedFormat(parent_data);
		    ExtractIdColumnAsStrings(chunk, 2, columns.name_type, name_text, name_null);
		    if (columns.has_label) {
			    chunk.data[label_col].ToUnifiedFormat(label_data);
		    }
		    if (row_values) {
			    chunk.data[length_col].ToUnifiedFormat(length_data);
			    chunk.data[length_col + 1].ToUnifiedFormat(edge_data);
		    }
		    for (idx_t i = 0; i < chunk.size(); i++) {
			    const auto ni = node_data.sel->get_index(i);
			    if (!node_data.validity.RowIsValid(ni)) {
				    throw InvalidInputException("%s: the tree '%s' cannot be %s: a row's node_index is NULL", fn, tree,
				                                use);
			    }
			    ids.push_back(UnifiedVectorFormat::GetData<int64_t>(node_data)[ni]);
			    const auto pi = parent_data.sel->get_index(i);
			    const bool parent_valid = parent_data.validity.RowIsValid(pi);
			    has_parent.push_back(parent_valid);
			    parent_ids.push_back(parent_valid ? UnifiedVectorFormat::GetData<int64_t>(parent_data)[pi] : 0);
			    names.push_back(name_null[i] ? std::nullopt : std::optional<std::string>(std::move(name_text[i])));
			    if (columns.has_label) {
				    const auto li = label_data.sel->get_index(i);
				    labels.push_back(label_data.validity.RowIsValid(li)
				                         ? std::optional<std::string>(
				                               UnifiedVectorFormat::GetData<string_t>(label_data)[li].GetString())
				                         : std::nullopt);
			    }
			    if (row_values) {
				    const auto bi = length_data.sel->get_index(i);
				    length_values.push_back(
				        length_data.validity.RowIsValid(bi)
				            ? std::optional<double>(UnifiedVectorFormat::GetData<double>(length_data)[bi])
				            : std::nullopt);
				    const auto ei = edge_data.sel->get_index(i);
				    edge_values.push_back(
				        edge_data.validity.RowIsValid(ei)
				            ? std::optional<int64_t>(UnifiedVectorFormat::GetData<int64_t>(edge_data)[ei])
				            : std::nullopt);
			    }
		    }
	    },
	    "tree table");

	IndexedTreeRows out;
	miint::DenseTree dense;
	try {
		// The index gets no lengths (see the header), so a length it would refuse stops nothing.
		std::vector<double> lengths(ids.size(), 0.0);
		dense = miint::DenseTree::FromRows(ids, std::move(parent_ids), std::move(has_parent), std::move(lengths));
		out.index = miint::TreeIndex::Build(dense.parent, dense.branch_length, &dense.node_ids,
		                                    miint::LengthPolicy::UnknownAllowed);
	} catch (const std::invalid_argument &e) {
		throw InvalidInputException("%s: the tree '%s' cannot be %s: %s", fn, tree, use, e.what());
	}
	// The rows came in the relation's order; the index numbers them by node_index.
	const size_t n = ids.size();
	out.rows.names.resize(n);
	out.rows.labels.resize(columns.has_label ? n : 0);
	out.rows.branch_lengths.resize(row_values ? n : 0);
	out.rows.edge_ids.resize(row_values ? n : 0);
	for (size_t i = 0; i < n; i++) {
		const uint32_t v = dense.find(ids[i]);
		out.rows.names[v] = std::move(names[i]);
		if (columns.has_label) {
			out.rows.labels[v] = std::move(labels[i]);
		}
		if (row_values) {
			out.rows.branch_lengths[v] = length_values[i];
			out.rows.edge_ids[v] = edge_values[i];
		}
	}
	out.rows.node_ids = std::move(dense.node_ids);
	return out;
}

std::vector<uint32_t> CheckTipNames(const char *fn, const std::string &tree_name, const IndexedTreeRows &tree) {
	const auto &rows = tree.rows;
	std::vector<uint32_t> tips;
	std::unordered_map<std::string_view, uint32_t> count;
	for (uint32_t v = 0; v < rows.names.size(); v++) {
		if (!tree.index.is_tip(v)) {
			continue;
		}
		const auto &name = rows.names[v];
		if (!name) {
			throw InvalidInputException("%s: the tip with node_index %d in tree '%s' has a NULL name", fn,
			                            rows.node_ids[v], tree_name);
		}
		if (name->empty()) {
			throw InvalidInputException("%s: the tip with node_index %d in tree '%s' has an empty name", fn,
			                            rows.node_ids[v], tree_name);
		}
		count[*name]++;
		tips.push_back(v);
	}
	for (const uint32_t v : tips) {
		const uint32_t c = count[*rows.names[v]];
		if (c > 1) {
			throw InvalidInputException(
			    "%s: tip name '%s' is on %d tips of the tree '%s'; a tip's name is its id, so it must be on one tip",
			    fn, *rows.names[v], static_cast<int64_t>(c), tree_name);
		}
	}
	return tips;
}

std::vector<std::optional<std::string>> *LabelTexts(const TreeColumns &columns, TreeRows &rows) {
	if (columns.has_label) {
		return &rows.labels;
	}
	if (columns.name_type.id() == LogicalTypeId::VARCHAR) {
		return &rows.names;
	}
	return nullptr;
}

} // namespace duckdb
