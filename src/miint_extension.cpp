#define DUCKDB_EXTENSION_MAIN

#include "miint_extension.hpp"
#include "aspera_utils.hpp"
#include <csignal>
#include <alignment_flag_functions.hpp>
#include <alignment_slice.hpp>
#include <alignment_functions.hpp>
#include <compress_intervals.hpp>
#include <cumulative_coverage.hpp>
#include <ks_2samp.hpp>
#include <compute_coverage_depth.hpp>
#include <copy_fasta.hpp>
#include <copy_gff.hpp>
#include <copy_fastq.hpp>
#include <copy_newick.hpp>
#include <copy_sam.hpp>
#include <copy_ubam.hpp>
#include <read_jplace_newick.hpp>
#include <read_newick.hpp>
#include <read_paf.hpp>
#include <read_gfa.hpp>
#include <phylo_independent_contrasts.hpp>
#include <phylo_ancestral_states.hpp>
#include <phylo_ancestral_parsimony.hpp>
#include <phylo_ancestral_ml.hpp>
#include <shear_tree.hpp>
#include <tree_ancestors.hpp>
#include <tree_lca.hpp>
#include <tree_nearest_tip.hpp>
#include <tree_node_depths.hpp>
#include <tree_insert_name_holders.hpp>
#include <tree_reroot.hpp>
#include <tree_resolve_multifurcations.hpp>
#include <tree_resolve_placement.hpp>
#include <kseq++/seqio.hpp>
#include <read_fastx.hpp>
#include <read_alignments.hpp>
#include <read_alignment_header.hpp>
#include <read_sequences_sam.hpp>
#include <read_sequences_sff.hpp>
#include "read_sra.hpp"
#include <align_minimap2.hpp>
#include <align_minimap2_sharded.hpp>
#include <save_minimap2_index.hpp>
#include <save_bowtie2_index.hpp>
#include <read_ncbi_fasta.hpp>
#include <read_ncbi.hpp>
#include <read_ncbi_annotation.hpp>
#include <read_ncbi_taxdump.hpp>
#include <read_gtdb.hpp>
#include <read_ncbi_lineage.hpp>
#include <parse_lineage.hpp>
#include <taxonomy_violations.hpp>
#include <tree_decorate.hpp>
#include <tree_promote_to_multifurcation.hpp>
#include <lineage_rank.hpp>
#include <gtdb_label.hpp>
#include <blast_search.hpp>
#include <read_ena.hpp>
#include <read_ena_attributes.hpp>
#include <read_ena_searchable_fields.hpp>
#include <read_ena_sequences.hpp>
#ifdef MIINT_HAS_CURL
#include <curl_send.hpp>
#endif
#include <insdc_accession_kind.hpp>
#include <ena_lifecycle_functions.hpp>
#include <ena_modify_functions.hpp>
#include <ena_secret.hpp>
#include <ena_storage.hpp>
#include <ena_upload_reads.hpp>
#include <miint_log.hpp>
#include <miint_macros.hpp>
#include <openmp_runtime_keepalive.hpp>
#include "duckdb/main/extension_helper.hpp"
#include "duckdb/main/database.hpp"
#include <sequence_functions.hpp>
#include <qc_functions.hpp>
#include <file_suffix_scan.hpp>
#include <formula_function.hpp>
#include <massql_function.hpp>
#include <woltka_ogu_function.hpp>
#include <mzml_peak_pair_function.hpp>
#ifdef MIINT_HAS_MAFFT
#include <align_mafft.hpp>
#endif
#ifdef MIINT_HAS_HMMER
#include "HmmerProfile.hpp"
#include "read_hmm.hpp"
#include "search_sequences_hmmsearch.hpp"
#include "search_sequences_nhmmer.hpp"
#endif
#ifdef MIINT_HAS_KREPP
#include "krepp_index_create.hpp"
#include "place_krepp.hpp"
#endif
#ifdef MIINT_HAS_ABPOA
#include <align_abpoa.hpp>
#include <consensus_abpoa.hpp>
#endif
#ifdef MIINT_HAS_SORTMERNA
#include <align_sortmerna.hpp>
#include <align_sortmerna_rrna.hpp>
#include <save_sortmerna_index.hpp>
#endif
#include <absquant.hpp>
#include <cluster_kmeans.hpp>
#include <cluster_upgma.hpp>
#include <community_distances.hpp>
#include <pick_anchors.hpp>
#include <mmvec.hpp>
#include <deblur_table_function.hpp>
#include <simulate_resemblance.hpp>
#include <align_pairwise_wfa2_functions.hpp>
#include <align_pairwise_ksw2_functions.hpp>
#include <align_pairwise_ksw2_dual_affine_functions.hpp>
#include <align_pairwise_ksw2_splice_functions.hpp>
#include <extract_linked_amplicon.hpp>
#include <match_short_barcodes.hpp>
#include <compute_pileup.hpp>
#include <compute_msa_consensus.hpp>
#include <read_mzml.hpp>
#include <read_mzml_chromatograms.hpp>
#include <read_mzxml.hpp>
#include <rype_classify.hpp>
#include <rype_extract.hpp>
#include <rype_filter.hpp>
#include <rype_index_create.hpp>
#include <rype_log_ratio.hpp>
#include <sc_fit_function.hpp>
#include <sc_feature_importances_function.hpp>
#include <sc_predict_function.hpp>
#include <sc_model_features_function.hpp>
#include <sc_predict_proba_function.hpp>
#include <sc_shap_function.hpp>
#include <sc_cross_validate_function.hpp>
#ifdef MIINT_HAS_VSEARCH
#include <uchime_ref.hpp>
#include <uchime_denovo.hpp>
#include <mask_dust_function.hpp>
#include <merge_pairs_function.hpp>
#include <search_sequences.hpp>
#include <cluster_sequences.hpp>
#endif
#include <procrustes_table_function.hpp>
#ifdef MIINT_HAS_UNIFRAC
#include <unifrac_table_functions.hpp>
#endif
#ifdef MIINT_HAS_SYLPH
#include <sylph_index_create.hpp>
#include <sylph_profile.hpp>
#endif
#ifdef MIINT_HAS_ST3
#include <sourcetracker_function.hpp>
#endif
#include <duckdb/parser/parsed_data/create_scalar_function_info.hpp>
#include <duckdb/main/config.hpp>
#include <duckdb/storage/storage_extension.hpp>
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/string_vector.hpp"
#include <htslib-1.22.1/htslib/hts.h>
#include <kseq++/config.hpp>
#include <zlib.h>
#ifdef MIINT_HAS_LIBDEFLATE
#include <libdeflate.h>
#endif

#ifdef MIINT_HAS_HDF5
#include <copy_biom.hpp>
#include <read_biom.hpp>
#include <hdf5.h>
#endif

#ifdef MIINT_HAS_GPL_BOUNDARY
#include <align_bowtie2.hpp>
#include <align_bowtie2_sharded.hpp>
#include <gpl_boundary_version.hpp>
#include <install_gpl_boundary.hpp>
#include <install_skb_arrow.hpp>
#include <phylogeny_fasttree.hpp>
#include <predict_genes.hpp>
#include <skb_arrow_functions.hpp>
#else
#include <install_report.hpp>
#endif

namespace fs = std::filesystem;

// ext/miint-rust-glue/src/lib.rs: seeds rayon's global pool under Emscripten.
extern "C" void miint_rust_glue_init();

namespace duckdb {

void SetDependencyLogging() {
	// HTSlib and HDF5 had runtime logging behaviors. Disable globally
	// for now. It's unclear whether these should be exposed or the
	// exact benefit, we will defer that decision for the future.
	hts_set_log_level(HTS_LOG_ERROR);
#ifdef MIINT_HAS_HDF5
	{
		std::lock_guard<std::mutex> hdf5_guard(miint::g_hdf5_mutex);
		H5Eset_auto(H5E_DEFAULT, nullptr, nullptr);
	}
#endif
}

void SetupSignalHandling() {
#if MIINT_ASPERA_SUPPORTED || defined(MIINT_HAS_GPL_BOUNDARY)
	// Ignore SIGPIPE globally so that writes to closed pipes return EPIPE instead of
	// killing the process. Needed for AsperaProcess and gpl-boundary's ChildProcess +
	// Session, where pipes may close unexpectedly.
	// Note: This is a PROCESS-WIDE setting that persists for the lifetime of the process.
	// Setting it once at extension load is thread-safe (vs calling signal() from multiple threads).
	// gpl_boundary::Session ALSO uses pthread_sigmask + sigtimedwait per-thread inside its
	// hot loop — that's per-thread defense; this is the global no-kill backstop.
	std::signal(SIGPIPE, SIG_IGN);
#endif
}

static void MiintVersionFunction(DataChunk &args, ExpressionState &state, Vector &result) {
#ifdef EXT_VERSION_MIINT
	result.Reference(Value(EXT_VERSION_MIINT), count_t(args.size()));
#else
	result.Reference(Value("unversioned"), count_t(args.size()));
#endif
}

struct MiintVersionsData : public TableFunctionData {
	vector<pair<string, string>> versions;
	bool done = false;
};

static unique_ptr<FunctionData> MiintVersionsBind(ClientContext &context, TableFunctionBindInput &input,
                                                  vector<LogicalType> &return_types, vector<Identifier> &names) {
	auto data = make_uniq<MiintVersionsData>();
	names = {"library", "version"};
	return_types = {LogicalType::VARCHAR, LogicalType::VARCHAR};

#ifdef EXT_VERSION_MIINT
	data->versions.emplace_back("miint", EXT_VERSION_MIINT);
#else
	data->versions.emplace_back("miint", "unversioned");
#endif
	data->versions.emplace_back("htslib", hts_version());
	data->versions.emplace_back("minimap2", MINIMAP2_GIT_VERSION);
	data->versions.emplace_back("kseq++", KSEQPP_PROJECT_VERSION);
	// LBFGS++ ships no version macro, so the release is spelled out here. It is
	// pinned by checksum in ext/LBFGSpp/PROVENANCE.md -- update both together.
	data->versions.emplace_back("LBFGS++", "0.4.0");
	data->versions.emplace_back("WFA2-lib", WFA2_GIT_VERSION);
#ifdef MIINT_HAS_HDF5
#ifdef H5_VERS_STR
	data->versions.emplace_back("HDF5", H5_VERS_STR);
#elif defined(H5_VERSION)
	data->versions.emplace_back("HDF5", H5_VERSION);
#else
	data->versions.emplace_back("HDF5", std::to_string(H5_VERS_MAJOR) + "." + std::to_string(H5_VERS_MINOR) + "." +
	                                        std::to_string(H5_VERS_RELEASE));
#endif
#endif
	data->versions.emplace_back("zlib", zlibVersion());
#ifdef MIINT_HAS_LIBDEFLATE
	data->versions.emplace_back("libdeflate", LIBDEFLATE_VERSION_STRING);
#endif
#ifdef MIINT_HAS_CURL
	data->versions.emplace_back("libcurl", miint::GetCurlVersion());
#endif
	data->versions.emplace_back("rype", RYPE_GIT_VERSION);
	data->versions.emplace_back("sc", SC_GIT_VERSION);
#ifdef MIINT_HAS_VSEARCH
	data->versions.emplace_back("vsearch", VSEARCH_GIT_VERSION);
#ifdef SIMDE_GIT_VERSION
	// Defined only where vsearch is built on SIMDe (wasm).
	data->versions.emplace_back("simde", SIMDE_GIT_VERSION);
#endif
#endif
#ifdef MIINT_HAS_HMMER
	data->versions.emplace_back("hmmer", HMMER_GIT_VERSION);
	data->versions.emplace_back("easel", EASEL_GIT_VERSION);
#endif
#ifdef MIINT_HAS_MAFFT
	data->versions.emplace_back("mafft", MAFFT_GIT_VERSION);
#endif
#ifdef MIINT_HAS_SORTMERNA
	data->versions.emplace_back("sortmerna", SORTMERNA_GIT_VERSION);
	data->versions.emplace_back("parasail", PARASAIL_GIT_VERSION);
#endif
#ifdef MIINT_HAS_ABPOA
	data->versions.emplace_back("abpoa", ABPOA_GIT_VERSION);
#endif
#ifdef MIINT_HAS_SYLPH
	data->versions.emplace_back("sylph", SYLPH_GIT_VERSION);
#endif
#ifdef MIINT_HAS_ST3
	data->versions.emplace_back("st3", ST3_GIT_VERSION);
#endif
#ifdef MIINT_HAS_KREPP
	data->versions.emplace_back("krepp", KREPP_GIT_VERSION);
	data->versions.emplace_back("krepp-version", miint::KreppVersionString());
	// A row only when krepp's OpenMP regions are compiled in, which is what
	// decides whether krepp_index_create accepts threads > 1. Reported rather
	// than left to the wall clock, since a build without it refuses the
	// parameter outright.
	if (miint::KreppIndexThreadsSupported()) {
		data->versions.emplace_back("krepp-openmp", "enabled");
	}
#endif
#ifdef MIINT_HAS_UNIFRAC
	data->versions.emplace_back("unifrac", UNIFRAC_GIT_VERSION);
	data->versions.emplace_back("scikit-bio-binaries", SKBB_GIT_VERSION);
#endif
#ifdef MIINT_HAS_GPL_BOUNDARY
	// The daemon and the helper are installed at run time, so these rows report the protocol this build requires of
	// each, not a release; asking them would spawn them. install_gpl_boundary() and install_skb_arrow() report
	// releases.
	data->versions.emplace_back("gpl-boundary", GplBoundaryProtocol());
	data->versions.emplace_back("skb-arrow", SkbArrowProtocol());
#endif
	return data;
}

static void MiintVersionsExecute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &data = data_p.bind_data->CastNoConst<MiintVersionsData>();
	if (data.done) {
		output.SetChildCardinality(0);
		return;
	}
	idx_t count = data.versions.size();
	for (idx_t i = 0; i < count; i++) {
		FlatVector::GetDataMutable<string_t>(output.data[0])[i] =
		    StringVector::AddString(output.data[0], data.versions[i].first);
		FlatVector::GetDataMutable<string_t>(output.data[1])[i] =
		    StringVector::AddString(output.data[1], data.versions[i].second);
	}
	output.SetChildCardinality(count);
	data.done = true;
}

static void LoadInternal(ExtensionLoader &loader) {
	// TODO: use [[nodiscard]] throughout in headers
	// TODO: //! comment on headers

	// Before anything can reach rype or sc: on DuckDB-Wasm this gives rayon a
	// pool it can actually run (the calling thread); elsewhere it does nothing.
	miint_rust_glue_init();

	// Before anything can enter OpenMP: a static libomp must outlive every thread
	// DuckDB runs miint on.
	miint::KeepOpenMPRuntimeAlive();

	miint::RegisterMiintLogType(loader.GetDatabaseInstance());
	miint::RegisterENASecretType(loader);

	auto &ena_db_config = DBConfig::GetConfig(loader.GetDatabaseInstance());
	StorageExtension::Register(ena_db_config, "ena", make_shared_ptr<ENAStorageExtension>());

	// Session-scoped flag that flips ena.* INSERT from ADD to VALIDATE
	// (server-side dry-run). When true, the next INSERT INTO ena.X builds a
	// VALIDATE envelope instead of ADD: no accessions are assigned, the
	// alias-collision check is skipped (the user may legitimately validate
	// against an alias they've already registered), and the
	// ena.submission_log row records action='VALIDATE' with empty
	// object_aliases / object_accessions. Default false → existing ADD path.
	ena_db_config.AddExtensionOption("miint_ena_validate_only",
	                                 "When true, the next INSERT INTO ena.* is sent as a Webin V2 VALIDATE "
	                                 "(server-side dry-run) instead of ADD. No accessions are returned. "
	                                 "Default false.",
	                                 LogicalType::BOOLEAN, Value::BOOLEAN(false));

	// Byte ceiling on one Arrow record batch's sequence payload in the RYpe input
	// stream. Bounds how much sequence data is resident at once independently of
	// the row count RYpe's batch sizing produces (the-miint/Qiita#459); see
	// RYPE_ARROW_BATCH_BYTES in src/include/rype_input_stream.hpp for why it is a
	// power of two. Lowering it is how test/sql/rype_input_stream_batching.test
	// reaches the multi-batch path without a quarter-gigabyte fixture.
	ena_db_config.AddExtensionOption(
	    "miint_rype_arrow_batch_bytes",
	    "Byte ceiling on one Arrow record batch's sequence payload in the RYpe functions that read a relation: "
	    "rype_classify, rype_filter, rype_log_ratio and rype_extract_*. 0 disables the ceiling, restoring a single "
	    "unbounded batch. Default 256 MiB.",
	    LogicalType::BIGINT, Value::BIGINT(NumericCast<int64_t>(RYPE_ARROW_BATCH_BYTES)));

	// Rows per rype_filter group, each group one RYpe call. 0 sizes groups from the
	// memory budget. Tests set it to make groups of one row, or groups that end
	// inside a scan chunk.
	ena_db_config.AddExtensionOption("miint_rype_filter_group_rows",
	                                 "Rows per rype_filter group, each classified by one RYpe call. 0 (the default) "
	                                 "sizes groups from the memory budget.",
	                                 LogicalType::BIGINT, Value::BIGINT(0));

	// Where the NCBI clients send their requests, so a mirror or a test server can stand
	// in for NCBI.
	ena_db_config.AddExtensionOption("miint_ncbi_eutils_url",
	                                 "Base URL of NCBI E-utilities, which read_ncbi, read_ncbi_fasta, "
	                                 "read_ncbi_annotation and read_ncbi_lineage call. The Datasets API, which "
	                                 "read_ncbi_fasta uses for assemblies, keeps its own URL.",
	                                 LogicalType::VARCHAR, Value(miint::NCBIClient::EUTILS_BASE));
	ena_db_config.AddExtensionOption("miint_blast_url", "URL of the NCBI BLAST URL API, which blast calls.",
	                                 LogicalType::VARCHAR, Value(miint::BlastClient::BLAST_BASE));
	// Where the GTDB readers download a release from, and keep it.
	ena_db_config.AddExtensionOption("miint_gtdb_url",
	                                 "Base URL of GTDB's releases, from which read_gtdb_metadata and "
	                                 "read_gtdb_qc_failed download a release's files.",
	                                 LogicalType::VARCHAR, Value(ReadGtdbFunctions::DEFAULT_URL));
	ena_db_config.AddExtensionOption("miint_gtdb_cache_dir",
	                                 "Where read_gtdb_metadata and read_gtdb_qc_failed keep the releases they "
	                                 "download. Empty (the default) means ${XDG_CACHE_HOME:-~/.cache}/miint/gtdb.",
	                                 LogicalType::VARCHAR, Value(""));
	ena_db_config.AddExtensionOption("miint_sra_run_url",
	                                 "URL of a run's .sra object, which read_ncbi_sra_sequences reads; {acc} stands "
	                                 "for the run accession.",
	                                 LogicalType::VARCHAR, Value(ReadNcbiSraSequencesTableFunction::DEFAULT_RUN_URL));

	// Spots per read_sra work unit: the unit of parallel decoding and of output batches. Tests
	// lower it to spread a small fixture over several units and threads.
	ena_db_config.AddExtensionOption("miint_sra_spots_per_unit",
	                                 "Spots per read_sra work unit, the unit of parallel decoding. 0 uses the default "
	                                 "(131072).",
	                                 LogicalType::BIGINT, Value::BIGINT(0));
	// Bytes per range request when a remote .sra is read. Tests lower it to spread a small fixture
	// over many blocks fetched at once.
	ena_db_config.AddExtensionOption("miint_sra_fetch_block_size",
	                                 "Bytes per range request when reading a remote .sra file. 0 uses the default "
	                                 "(2097152), which is also the most allowed.",
	                                 LogicalType::BIGINT, Value::BIGINT(0));

	ScalarFunction version_func("miint_version", {}, LogicalType::VARCHAR, MiintVersionFunction);
	loader.RegisterFunction(version_func);

	TableFunction versions_table_func("miint_versions", {}, MiintVersionsExecute, MiintVersionsBind);
	loader.RegisterFunction(versions_table_func);

	ReadFastxTableFunction::Register(loader);
	ReadAlignmentsTableFunction::Register(loader);
	ReadAlignmentHeaderTableFunction::Register(loader);
	ReadSequencesSamTableFunction::Register(loader);
	ReadSequencesSFFTableFunction::Register(loader);
	ReadSraTableFunction::Register(loader);
	ReadNcbiSraSequencesTableFunction::Register(loader);
#ifdef MIINT_HAS_HDF5
	ReadBIOMTableFunction::Register(loader);
#endif
	ReadNewickTableFunction::Register(loader);
	ReadPafTableFunction::Register(loader);
	ReadGfaTableFunction::Register(loader);
	ReadJplaceNewickTableFunction::Register(loader);
	TreeResolvePlacementTableFunction::Register(loader);
	ShearTreeTableFunction::Register(loader);
	TreeNearestTipTableFunction::Register(loader);
	TreeLcaTableFunction::Register(loader);
	TreeNodeDepthsTableFunction::Register(loader);
	TreeAncestorsTableFunction::Register(loader);
	TreeResolveMultifurcationsTableFunction::Register(loader);
	TreeInsertNameHoldersTableFunction::Register(loader);
	TreeRerootTableFunction::Register(loader);
	PhyloIndependentContrastsTableFunction::Register(loader);
	PhyloAncestralStatesTableFunction::Register(loader);
	PhyloAncestralParsimonyTableFunction::Register(loader);
	PhyloAncestralMLTableFunction::Register(loader);
	AlignMinimap2TableFunction::Register(loader);
	AlignMinimap2ShardedTableFunction::Register(loader);
	SaveMinimap2IndexTableFunction::Register(loader);
#ifdef MIINT_HAS_GPL_BOUNDARY
	AlignBowtie2TableFunction::Register(loader);
	AlignBowtie2ShardedTableFunction::Register(loader);
	SaveBowtie2IndexTableFunction::Register(loader);
	RegisterBowtie2AvailableFunction(loader);
#else
	// Stub: bowtie2_available() always returns false when the gpl-boundary
	// subsystem is compiled out (e.g., on WASM/Windows). The table functions
	// (align_bowtie2 / align_bowtie2_sharded) are also unavailable in that
	// case — the daemon is the only path.
	ScalarFunction bowtie2_stub("bowtie2_available", {}, LogicalType::BOOLEAN,
	                            [](DataChunk &args, ExpressionState &state, Vector &result) {
		                            result.Reference(Value::BOOLEAN(false), count_t(args.size()));
	                            });
	loader.RegisterFunction(bowtie2_stub);
#endif
	ReadNCBIFastaTableFunction::Register(loader);
	ReadNCBITableFunction::Register(loader);
	ReadNCBIAnnotationTableFunction::Register(loader);
	ReadNCBITaxdumpTableFunction::Register(loader);
	ReadNCBITaxdumpMergedTableFunction::Register(loader);
	ReadNCBITaxdumpNamesTableFunction::Register(loader);
	ReadNCBITaxdumpDeletedTableFunction::Register(loader);
	ReadGtdbFunctions::Register(loader);
	ReadNCBILineageTableFunction::Register(loader);
	ParseLineageFunction::Register(loader);
	TaxonomyViolationsTableFunction::Register(loader);
	TreeDecorateFunctions::Register(loader);
	TreePromoteToMultifurcationTableFunction::Register(loader);
	LineageRankFunction::Register(loader);
	GtdbLabelFunctions::Register(loader);
	BlastSearchTableFunction::Register(loader);
	ReadENATableFunction::Register(loader);
	INSDCAccessionKindFunction::Register(loader);
	ReadENAAttributesTableFunction::Register(loader);
	ReadENASearchableFieldsTableFunction::Register(loader);
	ReadENASequencesTableFunction::Register(loader);
	ENAUploadReadsTableFunction::Register(loader);
	miint::RegisterENALifecycleTableFunctions(loader);
	miint::RegisterENAModifyTableFunctions(loader);

	AlignmentFlagFunctions::Register(loader);
	AlignmentSeqIdentityFunction::Register(loader);
	CigarSequenceIdentityFunction::Register(loader);
	CigarQueryLengthFunction::Register(loader);
	CigarQueryCoverageFunction::Register(loader);
	CigarQueryIntervalsFunction::Register(loader);
	CigarPooledIdentityFunction::Register(loader);
	CompressIntervalsFunction::Register(loader);
	CumulativeCoverageFunction::Register(loader);
	KsTwoSampleFunction::Register(loader);
	ComputeCoverageDepthFunction::Register(loader);
	AlignmentSliceTableFunction::Register(loader);
	SequenceFunctions::Register(loader);
	QcFunctions::Register(loader);
	FormulaFunction::Register(loader);
	MassQLFunction::Register(loader);
	WoltkaOguFunction::Register(loader);
	MzmlPeakPairFunction::Register(loader);
	RegisterProcrustes(loader);
#ifdef MIINT_HAS_UNIFRAC
	RegisterUnifracPcoa(loader);
	RegisterUnifracPermanova(loader);
	RegisterUnifracFaithPD(loader);
	RegisterUnifracDistances(loader);
	RegisterPcoaFromDistances(loader);
	RegisterProgressivePcoaFromDistances(loader);
	RegisterProgressivePcoaFromUnifrac(loader);
	RegisterProgressivePcoaFromFeatures(loader);
	RegisterPermanovaFromDistances(loader);
	RegisterRarefyFeatureTable(loader);
#endif

	AlignPairwiseWfa2ScoreFunction::Register(loader);
	AlignPairwiseWfa2CigarFunction::Register(loader);
	AlignPairwiseWfa2FullFunction::Register(loader);

	AlignPairwiseKsw2ScoreFunction::Register(loader);
	AlignPairwiseKsw2CigarFunction::Register(loader);
	AlignPairwiseKsw2FullFunction::Register(loader);

	AlignPairwiseKsw2DualAffineScoreFunction::Register(loader);
	AlignPairwiseKsw2DualAffineCigarFunction::Register(loader);
	AlignPairwiseKsw2DualAffineFullFunction::Register(loader);

	AlignPairwiseKsw2SpliceScoreFunction::Register(loader);
	AlignPairwiseKsw2SpliceCigarFunction::Register(loader);
	AlignPairwiseKsw2SpliceFullFunction::Register(loader);

	ExtractLinkedAmpliconFunction::Register(loader);
	MatchShortBarcodesTableFunction::Register(loader);
	ComputePileupTableFunction::Register(loader);
	ComputeMsaConsensusFunction::Register(loader);

#ifdef MIINT_HAS_MAFFT
	AlignMafftTableFunction::Register(loader);
#endif
#ifdef MIINT_HAS_ABPOA
	AlignAbpoaTableFunction::Register(loader);
	ConsensusAbpoaTableFunction::Register(loader);
#endif
#ifdef MIINT_HAS_SORTMERNA
	AlignSortMeRNATableFunction::Register(loader);
	AlignSortMeRNARRNATableFunction::Register(loader);
	SaveSortMeRNAIndexTableFunction::Register(loader);
#endif
#ifdef MIINT_HAS_HMMER
	// Before any HMMER call can happen; why is in miint::hmmer::Initialize().
	miint::hmmer::Initialize();
	ReadHmmTableFunction::Register(loader);
	SearchSequencesHmmsearchTableFunction::Register(loader);
	SearchSequencesNhmmerTableFunction::Register(loader);
#endif
#ifdef MIINT_HAS_KREPP
	// Before any krepp call can happen, which is what krepp's set_error_handler
	// asks for: error_exit reads the handler without a lock, so installing it
	// later - once a query might already be inside krepp - would be a data
	// race. Turns krepp's std::exit into an exception for place_krepp too.
	miint::InstallKreppErrorHandler();
	KreppIndexCreateTableFunction::Register(loader);
	PlaceKreppTableFunction::Register(loader);
#endif
#ifdef MIINT_HAS_SYLPH
	SylphProfileTableFunction::Register(loader);
	SylphIndexCreateTableFunction::Register(loader);
#endif
#ifdef MIINT_HAS_ST3
	RegisterSourcetracker(loader);
#endif
#ifdef MIINT_HAS_GPL_BOUNDARY
	PhylogenyFastTreeTableFunction::Register(loader);
	PhylogenyFastTreeAvailableScalar::Register(loader);
	PredictGenesTableFunction::Register(loader);
	InstallGplBoundaryScalar::Register(loader);
	RegisterSkbArrowInstallFunctions(loader);
	RegisterSkbArrowFunctions(loader);
#else
	// Stub: phylogeny_fasttree_available() always returns false when gpl-boundary
	// support is compiled out (e.g., on WASM/Windows).
	ScalarFunction phylogeny_fasttree_stub("phylogeny_fasttree_available", {}, LogicalType::BOOLEAN,
	                                       [](DataChunk &args, ExpressionState &state, Vector &result) {
		                                       result.Reference(Value::BOOLEAN(false), count_t(args.size()));
	                                       });
	loader.RegisterFunction(phylogeny_fasttree_stub);

	// Stubs: install_gpl_boundary() and install_skb_arrow() report that the
	// platform can't run their tool at all, so installing wouldn't help.
	const auto register_install_stub = [&loader](const char *name, const string &tool) {
		const string msg = string(name) +
		                   ": this miint build was compiled without MIINT_ENABLE_GPL_BOUNDARY (typically "
		                   "WASM or Windows). " +
		                   tool + " is not supported on this platform.";
		const scalar_function_t exec = [msg](DataChunk &args, ExpressionState &state, Vector &result) {
			SetInstallReport(result, false, "", "", msg);
		};
		loader.RegisterFunction(InstallFunctionSet(name, exec));
	};
	register_install_stub("install_gpl_boundary", "gpl-boundary");
	register_install_stub("install_skb_arrow", "skb-arrow");

	// Stub: skb_arrow_available() always returns false. Volatile, as the real one is.
	ScalarFunction skb_arrow_available_stub("skb_arrow_available", {}, LogicalType::BOOLEAN,
	                                        [](DataChunk &args, ExpressionState &state, Vector &result) {
		                                        result.Reference(Value::BOOLEAN(false), count_t(args.size()));
	                                        });
	skb_arrow_available_stub.SetVolatile();
	loader.RegisterFunction(skb_arrow_available_stub);
#endif
	DeblurTableFunction::Register(loader);
	RegisterSimulateResemblance(loader);
	// Beta-diversity / ordination toolset. Independent of the UniFrac feature:
	// these are pure in-repo C++ over generic table readers, so they are always
	// registered. (`pcoa` / `permanova`, which consume their output, do need
	// scikit-bio-binaries and stay behind MIINT_HAS_UNIFRAC below.)
	RegisterCommunityDistances(loader);
	RegisterAbsQuant(loader);
	RegisterAbsQuantCellCounts(loader);
	RegisterAbsQuantOrfCopies(loader);
	RegisterClusterKmeans(loader);
	RegisterClusterUpgma(loader);
	RegisterPickAnchors(loader);

	// Multi-omics: MMvec joint embeddings of two paired count modalities. Pure
	// in-repo C++ over the same generic table readers, so likewise always on.
	RegisterMmvecFit(loader);
	RegisterMmvecRanks(loader);
	RegisterMmvecPredict(loader);
	RegisterMmvecScore(loader);

#ifdef MIINT_HAS_HDF5
	CopyBiomFunction::Register(loader);
#endif
	CopyFastqFunction::Register(loader);
	CopyFastaFunction::Register(loader);
	CopyGffFunction::Register(loader);
	CopyNewickFunction::Register(loader);
	CopySAMFunction::Register(loader);
	CopyUBAMFunction::Register(loader);

	ReadMzMLTableFunction::Register(loader);
	ReadMzMLChromatogramsTableFunction::Register(loader);
	ReadMzXMLTableFunction::Register(loader);

	// Ensure dependency extensions are loaded before registering macros that
	// reference their functions (e.g., read_jplace needs json's read_json,
	// parse_gff_attributes needs core_functions' map_from_entries).
	auto &instance = loader.GetDatabaseInstance();
	for (const auto *dep : {"json", "core_functions"}) {
		if (!instance.ExtensionIsLoaded(dep)) {
			ExtensionHelper::TryAutoLoadExtension(instance, dep);
		}
#ifdef DUCKDB_BUILD_LIBRARY
		// LoadExtension links against symbols not available in loadable extension builds
		// (DuckDB v2.0 undefines DUCKDB_BUILD_LIBRARY for loadable targets).
		if (!instance.ExtensionIsLoaded(dep)) {
			DuckDB db_wrapper(instance);
			ExtensionHelper::LoadExtension(db_wrapper, dep);
		}
#endif
	}

	MIINTMacros::Register(loader);

	// FROM 'reads.fq.gz' reads with read_fastx, as FROM 'x.parquet' reads with read_parquet.
	RegisterFileSuffixScan(loader);

	RypeClassifyTableFunction::Register(loader);
	RypeFilterTableFunction::Register(loader);
	RypeExtractMinimizerSetTableFunction::Register(loader);
	RypeExtractStrandMinimizersTableFunction::Register(loader);
	RypeLogRatioTableFunction::Register(loader);
	RypeIndexCreateTableFunction::Register(loader);

	ScFitFunction::Register(loader);
	ScFeatureImportancesFunction::Register(loader);
	ScPredictFunction::Register(loader);
	ScModelFeaturesFunction::Register(loader);
	ScPredictProbaFunction::Register(loader);
	ScShapFunction::Register(loader);
	ScCrossValidateFunction::Register(loader);
#ifdef MIINT_HAS_VSEARCH
	UchimeRefTableFunction::Register(loader);
	UchimeDenovoTableFunction::Register(loader);
	MaskDustFunction::Register(loader);
	MergePairsFunction::Register(loader);
	SearchSequencesTableFunction::Register(loader);
	ClusterSequencesTableFunction::Register(loader);
#endif
}

void MiintExtension::Load(ExtensionLoader &loader) {
	SetDependencyLogging();
	SetupSignalHandling();
	LoadInternal(loader);
}

std::string MiintExtension::Name() {
	return "miint";
}

std::string MiintExtension::Version() const {
#ifdef EXT_VERSION_MIINT
	return EXT_VERSION_MIINT;
#else
	return "unversioned";
#endif
}

} // namespace duckdb

extern "C" {

DUCKDB_CPP_EXTENSION_ENTRY(miint, loader) {
	duckdb::SetDependencyLogging();
	duckdb::SetupSignalHandling();
	duckdb::LoadInternal(loader);
}
}
