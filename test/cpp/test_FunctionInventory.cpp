// The inventory of miint's table functions and COPY formats: each has an entry saying how it keeps output order on
// several threads, and the checker fails when a registration has no entry or its callbacks contradict the entry's
// class. Under the default preserve_insertion_order, a reader that declares neither NO_ORDER nor a batch index runs
// its order-keeping consumers on one thread, and a writer without its batch callbacks writes on one thread. Only a
// test written to look for it sees that, so the inventory checks every registration for it.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "duckdb/catalog/catalog.hpp"
#include "duckdb/catalog/catalog_entry/copy_function_catalog_entry.hpp"
#include "duckdb/catalog/catalog_entry/schema_catalog_entry.hpp"
#include "duckdb/catalog/catalog_entry/table_function_catalog_entry.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/main/connection.hpp"
#include "duckdb/main/database.hpp"

#include <algorithm>
#include <map>
#include <string>
#include <vector>

using Catch::Matchers::ContainsSubstring;

namespace {

enum class Kind { TABLE, COPY };

// What one table-function overload, or a COPY function, sets.
struct Callbacks {
	bool no_order = false; // order_preservation_type is NO_ORDER
	bool get_partition_data = false;
	bool execution_mode = false;
	bool prepare_batch = false;
	bool flush_batch = false;
	bool plan = false;
};

struct Registration {
	std::string name;
	Kind kind;
	std::vector<Callbacks> overloads; // a COPY function has one
};

enum class Class {
	// Table functions
	BATCH_INDEX, // every overload sets get_partition_data and none is NO_ORDER
	NO_ORDER,    // every overload is NO_ORDER and none sets get_partition_data
	ONE_THREAD,  // neither; nothing here can see MaxThreads()
	// COPY formats
	BATCH_WRITER,    // execution_mode, prepare_batch and flush_batch
	REBINDS,         // plan, and `detail` names a registered BATCH_WRITER; the format's tests check plan rebinds there
	REWRITES_TO_CSV, // plan
	// Either: no order declaration (table), or no execution_mode or batch callback (COPY), with the reason in `detail`.
	// execution_mode alone lets a format choose PARALLEL_COPY_TO_FILE, which splits its rows across threads.
	EXEMPT,
};

struct Entry {
	std::string name;
	Class cls;
	std::string detail; // EXEMPT: why; REBINDS: the format it rebinds to
};

struct Report {
	std::vector<std::string> failures; // each names the function and what does not match
	std::vector<std::string> absent;   // listed names that nothing registers
};

const char *ClassName(Class cls) {
	switch (cls) {
	case Class::BATCH_INDEX:
		return "batch index";
	case Class::NO_ORDER:
		return "no order";
	case Class::ONE_THREAD:
		return "one thread";
	case Class::BATCH_WRITER:
		return "batch writer";
	case Class::REBINDS:
		return "rebinds";
	case Class::REWRITES_TO_CSV:
		return "rewrites to CSV";
	case Class::EXEMPT:
		return "exempt";
	}
	return "unknown class";
}

const char *KindName(Kind kind) {
	return kind == Kind::TABLE ? "table function" : "COPY format";
}

// The kind a class is for; EXEMPT is for either.
bool ClassFits(Class cls, Kind kind) {
	switch (cls) {
	case Class::BATCH_INDEX:
	case Class::NO_ORDER:
	case Class::ONE_THREAD:
		return kind == Kind::TABLE;
	case Class::BATCH_WRITER:
	case Class::REBINDS:
	case Class::REWRITES_TO_CSV:
		return kind == Kind::COPY;
	case Class::EXEMPT:
		return true;
	}
	return false;
}

// What one overload sets that its class forbids, or lacks that its class requires.
std::vector<std::string> Mismatches(Kind kind, Class cls, const Callbacks &c) {
	std::vector<std::string> out;
	auto require = [&](bool set, const char *callback) {
		if (!set) {
			out.push_back(std::string("sets no ") + callback);
		}
	};
	auto forbid = [&](bool set, const char *callback) {
		if (set) {
			out.push_back(std::string("sets ") + callback);
		}
	};
	switch (cls) {
	case Class::BATCH_INDEX:
		require(c.get_partition_data, "get_partition_data");
		if (c.no_order) {
			out.push_back("is NO_ORDER");
		}
		break;
	case Class::NO_ORDER:
		if (!c.no_order) {
			out.push_back("is not NO_ORDER");
		}
		forbid(c.get_partition_data, "get_partition_data");
		break;
	case Class::BATCH_WRITER:
		require(c.execution_mode, "execution_mode");
		require(c.prepare_batch, "prepare_batch");
		require(c.flush_batch, "flush_batch");
		break;
	case Class::REBINDS:
	case Class::REWRITES_TO_CSV:
		require(c.plan, "plan");
		break;
	case Class::ONE_THREAD:
	case Class::EXEMPT:
		if (kind == Kind::TABLE) {
			if (c.no_order) {
				out.push_back("is NO_ORDER");
			}
			forbid(c.get_partition_data, "get_partition_data");
		} else {
			forbid(c.execution_mode, "execution_mode");
			forbid(c.prepare_batch, "prepare_batch");
			forbid(c.flush_batch, "flush_batch");
		}
		break;
	}
	return out;
}

Report CheckInventory(const std::vector<Registration> &registrations, const std::vector<Entry> &inventory) {
	auto find_entry = [&](const std::string &name) -> const Entry * {
		for (auto &entry : inventory) {
			if (entry.name == name) {
				return &entry;
			}
		}
		return nullptr;
	};
	auto find_registration = [&](const std::string &name) -> const Registration * {
		for (auto &reg : registrations) {
			if (reg.name == name) {
				return &reg;
			}
		}
		return nullptr;
	};

	Report report;
	std::map<std::string, size_t> listed;
	for (auto &entry : inventory) {
		listed[entry.name]++;
	}
	for (auto &name_count : listed) {
		if (name_count.second > 1) {
			report.failures.push_back(name_count.first + ": listed " + std::to_string(name_count.second) +
			                          " times in the inventory");
		}
	}
	for (auto &reg : registrations) {
		auto entry = find_entry(reg.name);
		if (!entry) {
			report.failures.push_back(reg.name + ": " + KindName(reg.kind) + " with no inventory entry");
			continue;
		}
		std::vector<std::string> problems;
		if (!ClassFits(entry->cls, reg.kind)) {
			auto other = reg.kind == Kind::TABLE ? Kind::COPY : Kind::TABLE;
			problems.push_back(std::string("a ") + KindName(other) + "'s class on a " + KindName(reg.kind));
		} else {
			auto n = reg.overloads.size();
			for (size_t i = 0; i < n; i++) {
				for (auto &mismatch : Mismatches(reg.kind, entry->cls, reg.overloads[i])) {
					problems.push_back(n == 1 ? mismatch
					                          : "overload " + std::to_string(i + 1) + " of " + std::to_string(n) + " " +
					                                mismatch);
				}
			}
			if (entry->cls == Class::EXEMPT && entry->detail.empty()) {
				problems.push_back("no reason given");
			}
			if (entry->cls == Class::REBINDS) {
				auto target = find_registration(entry->detail);
				auto target_entry = find_entry(entry->detail);
				if (!target || target->kind != Kind::COPY) {
					problems.push_back(entry->detail + " is not registered as a COPY format");
				} else if (!target_entry || target_entry->cls != Class::BATCH_WRITER) {
					problems.push_back(entry->detail + " is not a batch writer");
				}
			}
		}
		if (!problems.empty()) {
			auto failure = reg.name + " (" + ClassName(entry->cls) + "): " + problems[0];
			for (size_t i = 1; i < problems.size(); i++) {
				failure += "; " + problems[i];
			}
			report.failures.push_back(failure);
		}
	}
	for (auto &entry : inventory) {
		if (!find_registration(entry.name)) {
			report.absent.push_back(entry.name);
		}
	}
	return report;
}

Callbacks NoOrder() {
	Callbacks c;
	c.no_order = true;
	return c;
}

Callbacks BatchIndex() {
	Callbacks c;
	c.get_partition_data = true;
	return c;
}

Callbacks BatchWriter() {
	Callbacks c;
	c.execution_mode = true;
	c.prepare_batch = true;
	c.flush_batch = true;
	return c;
}

Callbacks Plan() {
	Callbacks c;
	c.plan = true;
	return c;
}

// The one failure a mismatched registration gives, naming the function and the mismatch.
void RequireOneFailure(const Report &report, const std::string &name, const std::string &mismatch) {
	REQUIRE(report.failures.size() == 1);
	CHECK_THAT(report.failures[0], ContainsSubstring(name));
	CHECK_THAT(report.failures[0], ContainsSubstring(mismatch));
	CHECK(report.absent.empty());
}

// Every miint table function and COPY format, by name, with its class, each kind in alphabetical order. An entry
// covers every overload of its name.
// clang-format off
const std::vector<Entry> INVENTORY {
	// Table functions
	{"absquant_cell_counts", Class::NO_ORDER, ""},
	{"absquant_fit_models", Class::NO_ORDER, ""},
	{"absquant_orf_copies", Class::NO_ORDER, ""},
	{"align_abpoa", Class::NO_ORDER, ""},
	{"align_bowtie2", Class::NO_ORDER, ""},
	{"align_bowtie2_sharded", Class::NO_ORDER, ""},
	{"align_mafft", Class::NO_ORDER, ""},
	{"align_minimap2", Class::NO_ORDER, ""},
	{"align_minimap2_sharded", Class::NO_ORDER, ""},
	{"align_sortmerna", Class::NO_ORDER, ""},
	{"align_sortmerna_rrna", Class::NO_ORDER, ""},
	{"alignment_slice", Class::NO_ORDER, ""},
	{"blast", Class::NO_ORDER, ""},
	{"cluster_kmeans", Class::NO_ORDER, ""},
	{"cluster_sequences_vsearch", Class::NO_ORDER, ""},
	{"cluster_upgma", Class::NO_ORDER, ""},
	{"community_distances", Class::NO_ORDER, ""},
	{"compute_pileup", Class::NO_ORDER, ""},
	{"consensus_abpoa", Class::NO_ORDER, ""},
	{"cross_validate_classifier", Class::ONE_THREAD, ""},
	{"cross_validate_regressor", Class::ONE_THREAD, ""},
	{"deblur", Class::NO_ORDER, ""},
	{"detect_chimera_uchime", Class::NO_ORDER, ""},
	{"detect_chimera_uchime_denovo", Class::NO_ORDER, ""},
	{"ena_cancel", Class::ONE_THREAD, ""},
	{"ena_hold", Class::ONE_THREAD, ""},
	{"ena_modify_experiment", Class::ONE_THREAD, ""},
	{"ena_modify_project", Class::ONE_THREAD, ""},
	{"ena_modify_run", Class::ONE_THREAD, ""},
	{"ena_modify_sample", Class::ONE_THREAD, ""},
	{"ena_release", Class::ONE_THREAD, ""},
	{"ena_searchable_fields", Class::ONE_THREAD, ""},
	{"ena_upload_reads", Class::NO_ORDER, ""},
	{"feature_importances", Class::ONE_THREAD, ""},
	{"fit_classifier", Class::ONE_THREAD, ""},
	{"fit_regressor", Class::ONE_THREAD, ""},
	{"krepp_index_create", Class::ONE_THREAD, ""},
	{"massql", Class::NO_ORDER, ""},
	{"match_short_barcodes", Class::NO_ORDER, ""},
	{"miint_versions", Class::ONE_THREAD, ""},
	{"mmvec_fit", Class::NO_ORDER, ""},
	{"mmvec_predict", Class::NO_ORDER, ""},
	{"mmvec_ranks", Class::NO_ORDER, ""},
	{"mmvec_score", Class::NO_ORDER, ""},
	{"model_features", Class::ONE_THREAD, ""},
	{"mzml_peak_pair", Class::NO_ORDER, ""},
	{"pcoa", Class::NO_ORDER, ""},
	{"permanova", Class::NO_ORDER, ""},
	{"phylo_ancestral_ml", Class::ONE_THREAD, ""},
	{"phylo_ancestral_parsimony", Class::ONE_THREAD, ""},
	{"phylo_ancestral_states", Class::ONE_THREAD, ""},
	{"phylo_independent_contrasts", Class::ONE_THREAD, ""},
	{"phylo_rpca", Class::ONE_THREAD, ""},
	{"phylogeny_fasttree", Class::NO_ORDER, ""},
	{"pick_anchors", Class::ONE_THREAD, ""},
	{"place_krepp", Class::NO_ORDER, ""},
	{"predict", Class::ONE_THREAD, ""},
	{"predict_genes", Class::ONE_THREAD, ""},
	{"predict_proba", Class::ONE_THREAD, ""},
	{"procrustes", Class::ONE_THREAD, ""},
	{"progressive_pcoa_from_distances", Class::ONE_THREAD, ""},
	{"progressive_pcoa_from_features", Class::ONE_THREAD, ""},
	{"progressive_pcoa_from_unifrac", Class::ONE_THREAD, ""},
	{"rarefy_feature_table", Class::ONE_THREAD, ""},
	{"read_alignment_header", Class::ONE_THREAD, ""},
	{"read_alignments", Class::BATCH_INDEX, ""},
	{"read_biom", Class::EXEMPT, "4 threads whose loading HDF5's global mutex serializes; left out of batch indexes by choice"},
	{"read_ena", Class::ONE_THREAD, ""},
	{"read_ena_attributes", Class::ONE_THREAD, ""},
	{"read_ena_sequences", Class::NO_ORDER, ""},
	{"read_fastx", Class::BATCH_INDEX, ""},
	{"read_gfa", Class::BATCH_INDEX, ""},
	{"read_gtdb_metadata", Class::ONE_THREAD, ""},
	{"read_gtdb_qc_failed", Class::ONE_THREAD, ""},
	{"read_hmm", Class::BATCH_INDEX, ""},
	{"read_jplace_newick", Class::EXEMPT, "one thread per file; a chunk can hold two files' rows, so no batch index"},
	{"read_mzml", Class::BATCH_INDEX, ""},
	{"read_mzml_chromatograms", Class::BATCH_INDEX, ""},
	{"read_mzxml", Class::BATCH_INDEX, ""},
	{"read_ncbi", Class::ONE_THREAD, ""},
	{"read_ncbi_annotation", Class::ONE_THREAD, ""},
	{"read_ncbi_fasta", Class::NO_ORDER, ""},
	{"read_ncbi_lineage", Class::ONE_THREAD, ""},
	{"read_ncbi_sra_sequences", Class::BATCH_INDEX, ""},
	{"read_ncbi_taxdump", Class::ONE_THREAD, ""},
	{"read_ncbi_taxdump_deleted", Class::ONE_THREAD, ""},
	{"read_ncbi_taxdump_merged", Class::ONE_THREAD, ""},
	{"read_ncbi_taxdump_names", Class::ONE_THREAD, ""},
	{"read_newick", Class::EXEMPT, "one thread per file; a chunk can hold two files' rows, so no batch index"},
	{"read_paf", Class::BATCH_INDEX, ""},
	{"read_sam", Class::BATCH_INDEX, ""},
	{"read_sequences_sam", Class::BATCH_INDEX, ""},
	{"read_sequences_sff", Class::EXEMPT, "up to 8 threads; a legacy format, left out of batch indexes by choice"},
	{"read_sra", Class::BATCH_INDEX, ""},
	{"rpca", Class::ONE_THREAD, ""},
	{"rpca_distances", Class::ONE_THREAD, ""},
	{"rype_classify", Class::NO_ORDER, ""},
	{"rype_extract_minimizer_set", Class::ONE_THREAD, ""},
	{"rype_extract_strand_minimizers", Class::ONE_THREAD, ""},
	{"rype_filter", Class::NO_ORDER, ""},
	{"rype_index_create", Class::ONE_THREAD, ""},
	{"rype_log_ratio", Class::ONE_THREAD, ""},
	{"save_bowtie2_index", Class::ONE_THREAD, ""},
	{"save_minimap2_index", Class::ONE_THREAD, ""},
	{"search_sequences_hmmsearch", Class::ONE_THREAD, ""},
	{"search_sequences_nhmmer", Class::ONE_THREAD, ""},
	{"search_sequences_vsearch", Class::NO_ORDER, ""},
	{"shap", Class::ONE_THREAD, ""},
	{"shear_tree", Class::ONE_THREAD, ""},
	{"simulate_cluster_otus", Class::NO_ORDER, ""},
	{"simulate_gradient_otus", Class::NO_ORDER, ""},
	{"skb_ancombc", Class::ONE_THREAD, ""},
	{"skb_mantel", Class::ONE_THREAD, ""},
	{"sourcetracker", Class::ONE_THREAD, ""},
	{"sylph_index_create", Class::ONE_THREAD, ""},
	{"sylph_profile", Class::NO_ORDER, ""},
	{"taxonomy_violations", Class::NO_ORDER, ""},
	{"tree_ancestors", Class::NO_ORDER, ""},
	{"tree_decorate", Class::ONE_THREAD, ""},
	{"tree_decorate_diagnostics", Class::ONE_THREAD, ""},
	{"tree_decorate_scores", Class::ONE_THREAD, ""},
	{"tree_insert_name_holders", Class::ONE_THREAD, ""},
	{"tree_lca", Class::NO_ORDER, ""},
	{"tree_lineages", Class::ONE_THREAD, ""},
	{"tree_nearest_tip", Class::NO_ORDER, ""},
	{"tree_node_depths", Class::NO_ORDER, ""},
	{"tree_promote_to_multifurcation", Class::ONE_THREAD, ""},
	{"tree_reroot", Class::ONE_THREAD, ""},
	{"tree_resolve_multifurcations", Class::ONE_THREAD, ""},
	{"tree_resolve_placement", Class::ONE_THREAD, ""},
	{"unifrac_distances", Class::NO_ORDER, ""},
	{"unifrac_faith_pd", Class::NO_ORDER, ""},
	{"unifrac_pcoa", Class::ONE_THREAD, ""},
	{"unifrac_permanova", Class::ONE_THREAD, ""},
	{"woltka_ogu", Class::NO_ORDER, ""},
	// COPY formats
	{"_miint_bam", Class::BATCH_WRITER, ""},
	{"_miint_fasta", Class::BATCH_WRITER, ""},
	{"_miint_fastq", Class::BATCH_WRITER, ""},
	{"_miint_sam", Class::BATCH_WRITER, ""},
	{"_miint_ubam", Class::BATCH_WRITER, ""},
	{"bam", Class::REBINDS, "_miint_bam"},
	{"biom", Class::EXEMPT, "writes once it has every row; on several threads its sample and feature ids reorder"},
	{"fasta", Class::REBINDS, "_miint_fasta"},
	{"fastq", Class::REBINDS, "_miint_fastq"},
	{"gff", Class::REWRITES_TO_CSV, ""},
	{"newick", Class::EXEMPT, "writes once it has every row; on several threads a node's children reorder"},
	{"sam", Class::REBINDS, "_miint_sam"},
	{"ubam", Class::REBINDS, "_miint_ubam"},
};
// clang-format on

// What miint registers in the catalog: table functions with every overload in their set, and COPY functions. Table
// macros, scalars and aggregates are out: a macro keeps the order of what it calls.
std::vector<Registration> MiintRegistrations(duckdb::Connection &con) {
	std::vector<Registration> out;
	auto &context = *con.context;
	con.BeginTransaction();
	for (auto &schema : duckdb::Catalog::GetAllSchemas(context)) {
		// Table functions share a catalog set with table macros, so this scan returns those too.
		schema.get().Scan(context, duckdb::CatalogType::TABLE_FUNCTION_ENTRY, [&](duckdb::CatalogEntry &entry) {
			if (entry.type != duckdb::CatalogType::TABLE_FUNCTION_ENTRY || !(entry.extension_name == "miint")) {
				return;
			}
			auto &set = entry.Cast<duckdb::TableFunctionCatalogEntry>().functions;
			Registration reg {entry.name.GetIdentifierName(), Kind::TABLE, {}};
			for (duckdb::idx_t i = 0; i < set.Size(); i++) {
				auto &function = *set.GetFunctionByOffset(i);
				Callbacks callbacks;
				callbacks.no_order = function.order_preservation_type == duckdb::OrderPreservationType::NO_ORDER;
				callbacks.get_partition_data = function.get_partition_data != nullptr;
				reg.overloads.push_back(callbacks);
			}
			out.push_back(std::move(reg));
		});
		schema.get().Scan(context, duckdb::CatalogType::COPY_FUNCTION_ENTRY, [&](duckdb::CatalogEntry &entry) {
			if (!(entry.extension_name == "miint")) {
				return;
			}
			auto &function = entry.Cast<duckdb::CopyFunctionCatalogEntry>().function;
			Callbacks callbacks;
			callbacks.execution_mode = function.execution_mode != nullptr;
			callbacks.prepare_batch = function.prepare_batch != nullptr;
			callbacks.flush_batch = function.flush_batch != nullptr;
			callbacks.plan = function.plan != nullptr;
			out.push_back({entry.name.GetIdentifierName(), Kind::COPY, {callbacks}});
		});
	}
	con.Rollback();
	std::sort(out.begin(), out.end(), [](const Registration &a, const Registration &b) {
		return a.kind != b.kind ? a.kind < b.kind : a.name < b.name;
	});
	return out;
}

} // namespace

TEST_CASE("Every class passes a registration that matches it", "[inventory]") {
	// A checker that failed every registration would pass every failure case below; this one would catch it.
	std::vector<Registration> registrations {
	    {"read_indexed", Kind::TABLE, {BatchIndex(), BatchIndex()}},
	    {"read_unordered", Kind::TABLE, {NoOrder(), NoOrder()}},
	    {"read_serial", Kind::TABLE, {Callbacks {}}},
	    {"read_spanning", Kind::TABLE, {Callbacks {}}},
	    {"_hidden_fmt", Kind::COPY, {BatchWriter()}},
	    {"fmt", Kind::COPY, {Plan()}},
	    {"csvish", Kind::COPY, {Plan()}},
	    {"whole", Kind::COPY, {Callbacks {}}},
	};
	std::vector<Entry> inventory {
	    {"read_indexed", Class::BATCH_INDEX, ""}, {"read_unordered", Class::NO_ORDER, ""},
	    {"read_serial", Class::ONE_THREAD, ""},   {"read_spanning", Class::EXEMPT, "chunks span files"},
	    {"_hidden_fmt", Class::BATCH_WRITER, ""}, {"fmt", Class::REBINDS, "_hidden_fmt"},
	    {"csvish", Class::REWRITES_TO_CSV, ""},   {"whole", Class::EXEMPT, "must see every row"},
	};
	auto report = CheckInventory(registrations, inventory);
	CHECK(report.failures.empty());
	CHECK(report.absent.empty());
}

TEST_CASE("A table function with no entry fails, by name", "[inventory]") {
	auto report = CheckInventory({{"read_new", Kind::TABLE, {NoOrder()}}}, {});
	RequireOneFailure(report, "read_new", "no inventory entry");
}

TEST_CASE("A COPY format with no entry fails, by name", "[inventory]") {
	auto report = CheckInventory({{"newfmt", Kind::COPY, {BatchWriter()}}}, {});
	RequireOneFailure(report, "newfmt", "no inventory entry");
}

TEST_CASE("batch index fails when one overload lacks get_partition_data", "[inventory]") {
	// An overload added later without the callback keeps insertion order on one thread for its signature alone.
	auto report =
	    CheckInventory({{"read_x", Kind::TABLE, {BatchIndex(), Callbacks {}}}}, {{"read_x", Class::BATCH_INDEX, ""}});
	RequireOneFailure(report, "read_x", "get_partition_data");
}

TEST_CASE("no order fails when an overload keeps insertion order", "[inventory]") {
	auto report =
	    CheckInventory({{"read_x", Kind::TABLE, {NoOrder(), Callbacks {}}}}, {{"read_x", Class::NO_ORDER, ""}});
	RequireOneFailure(report, "read_x", "NO_ORDER");
}

TEST_CASE("no order fails when an overload sets get_partition_data", "[inventory]") {
	Callbacks both = NoOrder();
	both.get_partition_data = true;
	auto report = CheckInventory({{"read_x", Kind::TABLE, {both}}}, {{"read_x", Class::NO_ORDER, ""}});
	RequireOneFailure(report, "read_x", "get_partition_data");
}

TEST_CASE("batch index fails when an overload is NO_ORDER", "[inventory]") {
	// DuckDB keeps no order for a NO_ORDER source, whatever its batch index, so the files' order would be lost.
	Callbacks both = NoOrder();
	both.get_partition_data = true;
	auto report = CheckInventory({{"read_x", Kind::TABLE, {both}}}, {{"read_x", Class::BATCH_INDEX, ""}});
	RequireOneFailure(report, "read_x", "NO_ORDER");
}

TEST_CASE("one thread fails when an overload sets get_partition_data", "[inventory]") {
	auto report = CheckInventory({{"read_x", Kind::TABLE, {BatchIndex()}}}, {{"read_x", Class::ONE_THREAD, ""}});
	RequireOneFailure(report, "read_x", "get_partition_data");
}

TEST_CASE("exempt fails when an overload is NO_ORDER", "[inventory]") {
	auto report = CheckInventory({{"read_x", Kind::TABLE, {NoOrder()}}}, {{"read_x", Class::EXEMPT, "a reason"}});
	RequireOneFailure(report, "read_x", "NO_ORDER");
}

TEST_CASE("exempt fails without a reason", "[inventory]") {
	auto report = CheckInventory({{"read_x", Kind::TABLE, {Callbacks {}}}}, {{"read_x", Class::EXEMPT, ""}});
	RequireOneFailure(report, "read_x", "reason");
}

TEST_CASE("batch writer fails when it lacks one of its three callbacks", "[inventory]") {
	Callbacks partial = BatchWriter();
	std::string missing;
	SECTION("execution_mode") {
		partial.execution_mode = false;
		missing = "execution_mode";
	}
	SECTION("prepare_batch") {
		partial.prepare_batch = false;
		missing = "prepare_batch";
	}
	SECTION("flush_batch") {
		partial.flush_batch = false;
		missing = "flush_batch";
	}
	auto report = CheckInventory({{"_fmt", Kind::COPY, {partial}}}, {{"_fmt", Class::BATCH_WRITER, ""}});
	RequireOneFailure(report, "_fmt", missing);
}

TEST_CASE("rebinds fails without plan", "[inventory]") {
	auto report = CheckInventory({{"fmt", Kind::COPY, {Callbacks {}}}, {"_fmt", Kind::COPY, {BatchWriter()}}},
	                             {{"fmt", Class::REBINDS, "_fmt"}, {"_fmt", Class::BATCH_WRITER, ""}});
	RequireOneFailure(report, "fmt", "plan");
}

TEST_CASE("rebinds fails when its target is not registered", "[inventory]") {
	// A renamed hidden writer leaves the public format rebinding to nothing.
	auto report = CheckInventory({{"fmt", Kind::COPY, {Plan()}}}, {{"fmt", Class::REBINDS, "_gone"}});
	RequireOneFailure(report, "fmt", "_gone is not registered");
}

TEST_CASE("rebinds fails when its target is not a batch writer", "[inventory]") {
	auto report = CheckInventory({{"fmt", Kind::COPY, {Plan()}}, {"whole", Kind::COPY, {Callbacks {}}}},
	                             {{"fmt", Class::REBINDS, "whole"}, {"whole", Class::EXEMPT, "must see every row"}});
	RequireOneFailure(report, "fmt", "whole is not a batch writer");
}

TEST_CASE("rewrites to CSV fails without plan", "[inventory]") {
	auto report = CheckInventory({{"csvish", Kind::COPY, {Callbacks {}}}}, {{"csvish", Class::REWRITES_TO_CSV, ""}});
	RequireOneFailure(report, "csvish", "plan");
}

TEST_CASE("An exempt writer fails when it sets any of the three batch callbacks", "[inventory]") {
	Callbacks set;
	std::string callback;
	SECTION("execution_mode") {
		set.execution_mode = true;
		callback = "execution_mode";
	}
	SECTION("prepare_batch") {
		set.prepare_batch = true;
		callback = "prepare_batch";
	}
	SECTION("flush_batch") {
		set.flush_batch = true;
		callback = "flush_batch";
	}
	auto report = CheckInventory({{"whole", Kind::COPY, {set}}}, {{"whole", Class::EXEMPT, "must see every row"}});
	RequireOneFailure(report, "whole", callback);
}

TEST_CASE("A class of the other kind fails", "[inventory]") {
	// A table function's class on a COPY format, or the reverse, checks callbacks the registration cannot have.
	auto report = CheckInventory({{"read_x", Kind::TABLE, {BatchIndex()}}, {"fmt", Kind::COPY, {BatchWriter()}}},
	                             {{"read_x", Class::BATCH_WRITER, ""}, {"fmt", Class::BATCH_INDEX, ""}});
	REQUIRE(report.failures.size() == 2);
	CHECK_THAT(report.failures[0],
	           ContainsSubstring("read_x") && ContainsSubstring("batch writer") && ContainsSubstring("class on a"));
	CHECK_THAT(report.failures[1],
	           ContainsSubstring("fmt") && ContainsSubstring("batch index") && ContainsSubstring("class on a"));
	CHECK(report.absent.empty());
}

TEST_CASE("A table function's class fails on a COPY format that passes that class's own checks", "[inventory]") {
	// A COPY format with only plan sets none of the callbacks one thread forbids, so only the class's kind fails it.
	auto report = CheckInventory({{"fmt", Kind::COPY, {Plan()}}}, {{"fmt", Class::ONE_THREAD, ""}});
	RequireOneFailure(report, "fmt", "class on a");
}

TEST_CASE("A name listed twice fails, by name", "[inventory]") {
	// The checker reads one entry per name, so a second, of another class, would go unread while the inventory gave two
	// answers for one function.
	auto report = CheckInventory({{"read_x", Kind::TABLE, {BatchIndex()}}},
	                             {{"read_x", Class::BATCH_INDEX, ""}, {"read_x", Class::NO_ORDER, ""}});
	RequireOneFailure(report, "read_x", "listed 2 times");
}

TEST_CASE("A listed name that nothing registers is reported as absent, not failed", "[inventory]") {
	// A build without an optional feature registers fewer functions.
	auto report = CheckInventory({{"read_x", Kind::TABLE, {NoOrder()}}},
	                             {{"read_x", Class::NO_ORDER, ""}, {"read_optional", Class::ONE_THREAD, ""}});
	CHECK(report.failures.empty());
	REQUIRE(report.absent.size() == 1);
	CHECK(report.absent[0] == "read_optional");
}

TEST_CASE("Every miint table function and COPY format has an inventory entry that its registration matches",
          "[inventory]") {
	duckdb::DuckDB db(nullptr);
	duckdb::Connection con(db);
	auto registrations = MiintRegistrations(con);
	// With miint not loaded, or the scan finding nothing, there would be nothing to fail.
	auto is_table = [](const Registration &reg) {
		return reg.kind == Kind::TABLE;
	};
	REQUIRE(std::count_if(registrations.begin(), registrations.end(), is_table) > 0);
	REQUIRE(std::count_if(registrations.begin(), registrations.end(), is_table) < (long)registrations.size());

	auto report = CheckInventory(registrations, INVENTORY);
	for (auto &name : report.absent) {
		WARN(name << " has an inventory entry but is not registered in this build");
	}
	for (auto &failure : report.failures) {
		FAIL_CHECK(failure);
	}
}
