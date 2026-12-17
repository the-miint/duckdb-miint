#include "merge_pairs_function.hpp"
#include "QualScore.hpp"

#include "duckdb/common/exception.hpp"
#include "duckdb/common/types/string_type.hpp"
#include "duckdb/common/vector_operations/generic_executor.hpp"
#include "duckdb/execution/expression_executor.hpp"
#include "duckdb/function/scalar_function.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include "duckdb/planner/expression/bound_constant_expression.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/list_vector.hpp"
#include "duckdb/common/vector/string_vector.hpp"
#include "duckdb/common/vector/struct_vector.hpp"

#include "table_function_common.hpp"
#include "vsearch_error.hpp"
#include "vsearch_internal.hpp"

#include <memory>
#include <mutex>

namespace duckdb {

// Highest quality a merge accepts: what a FASTQ quality symbol can carry at
// offset 33. In the overlap, merged qualities are capped at 41, as vsearch's
// --fastq_mergepairs caps them.
static constexpr int MERGE_QMAX = 93;
static constexpr int MERGE_QMAXOUT = 41;

static void CheckMergeQualities(const uint8_t *qual, idx_t len) {
	for (idx_t j = 0; j < len; j++) {
		if (qual[j] > MERGE_QMAX) {
			throw InvalidInputException("merge_pairs_vsearch: quality %d is above the maximum of %d",
			                            static_cast<int>(qual[j]), MERGE_QMAX);
		}
	}
}

// ---------------------------------------------------------------------------
// Session: one MergePairs per query, built once, shared across threads
// (MergePairs::merge() is const). Released when the last ref drops.
// ---------------------------------------------------------------------------
struct MergePairsSession {
	std::once_flag init_flag;
	// Written once, under init_flag, then only read.
	Parameters params;
	std::unique_ptr<MergePairs> merger;

	void EnsureInit(int minovlen, int maxdiffs, double maxdiffpct, double maxee, int minlen, int maxlen) {
		std::call_once(init_flag, [&]() {
			params.opt_fastq_minovlen = minovlen;
			params.opt_fastq_maxdiffs = maxdiffs;
			params.opt_fastq_maxdiffpct = maxdiffpct;
			params.opt_fastq_maxee = maxee;
			params.opt_fastq_minlen = minlen;
			params.opt_fastq_maxlen = maxlen;
			params.opt_fastq_ascii = 33;
			params.opt_fastq_qmin = 0;
			params.opt_fastq_qmax = MERGE_QMAX;
			params.opt_fastq_qmaxout = MERGE_QMAXOUT;
			params.opt_fastq_qminout = 0;

			CallVsearchWrapper("merge_pairs_vsearch", [&] {
				miint::RunInVsearchSession(params, [&] { merger = std::make_unique<MergePairs>(params); });
			});
		});
	}

	MergePairsSession() = default;
	MergePairsSession(const MergePairsSession &) = delete;
	MergePairsSession &operator=(const MergePairsSession &) = delete;
};

// ---------------------------------------------------------------------------
// Bind data: stores merge parameters + shared session
// ---------------------------------------------------------------------------
struct MergePairsBindData : public FunctionData {
	int minovlen = 10;
	int maxdiffs = 10;
	double maxdiffpct = 100.0;
	double maxee = 1e18; // effectively unlimited
	int minlen = 1;
	int maxlen = 1000000; // effectively unlimited

	// Shared session: init-once, released when last BindData copy is destroyed
	std::shared_ptr<MergePairsSession> session;

	MergePairsBindData() : session(std::make_shared<MergePairsSession>()) {
	}

	unique_ptr<FunctionData> Copy() const override {
		auto copy = make_uniq<MergePairsBindData>();
		copy->minovlen = minovlen;
		copy->maxdiffs = maxdiffs;
		copy->maxdiffpct = maxdiffpct;
		copy->maxee = maxee;
		copy->minlen = minlen;
		copy->maxlen = maxlen;
		copy->session = session; // shared ownership
		return copy;
	}

	bool Equals(const FunctionData &other_p) const override {
		auto &other = other_p.Cast<MergePairsBindData>();
		return minovlen == other.minovlen && maxdiffs == other.maxdiffs && maxdiffpct == other.maxdiffpct &&
		       maxee == other.maxee && minlen == other.minlen && maxlen == other.maxlen;
	}

	static unique_ptr<MergePairsBindData> Defaults() {
		return make_uniq<MergePairsBindData>();
	}

	// Extract and validate parameters from the 10-arg overload (args 4-9)
	static unique_ptr<MergePairsBindData> FromArgs10(ClientContext &context,
	                                                 vector<unique_ptr<Expression>> &arguments) {
		for (idx_t i = 4; i < 10; i++) {
			if (!arguments[i]->IsFoldable()) {
				throw InvalidInputException(
				    "merge_pairs tuning parameters must be constant values, not column references");
			}
		}
		auto data = make_uniq<MergePairsBindData>();
		data->minovlen = ExpressionExecutor::EvaluateScalar(context, *arguments[4]).GetValue<int>();
		data->maxdiffs = ExpressionExecutor::EvaluateScalar(context, *arguments[5]).GetValue<int>();
		data->maxdiffpct = ExpressionExecutor::EvaluateScalar(context, *arguments[6]).GetValue<double>();
		data->maxee = ExpressionExecutor::EvaluateScalar(context, *arguments[7]).GetValue<double>();
		data->minlen = ExpressionExecutor::EvaluateScalar(context, *arguments[8]).GetValue<int>();
		data->maxlen = ExpressionExecutor::EvaluateScalar(context, *arguments[9]).GetValue<int>();

		if (data->minovlen < 1) {
			throw InvalidInputException("merge_pairs_vsearch: minovlen must be >= 1 (got %d)", data->minovlen);
		}
		if (data->maxdiffs < 0) {
			throw InvalidInputException("merge_pairs_vsearch: maxdiffs must be >= 0 (got %d)", data->maxdiffs);
		}
		if (data->maxdiffpct < 0.0 || data->maxdiffpct > 100.0) {
			throw InvalidInputException("merge_pairs_vsearch: maxdiffpct must be 0.0-100.0 (got %g)", data->maxdiffpct);
		}
		if (data->maxee <= 0.0) {
			throw InvalidInputException("merge_pairs_vsearch: maxee must be > 0.0 (got %g)", data->maxee);
		}
		if (data->minlen < 1) {
			throw InvalidInputException("merge_pairs_vsearch: minlen must be >= 1 (got %d)", data->minlen);
		}
		if (data->maxlen < 1) {
			throw InvalidInputException("merge_pairs_vsearch: maxlen must be >= 1 (got %d)", data->maxlen);
		}
		if (data->minlen > data->maxlen) {
			throw InvalidInputException("merge_pairs_vsearch: minlen (%d) must be <= maxlen (%d)", data->minlen,
			                            data->maxlen);
		}
		return data;
	}
};

// ---------------------------------------------------------------------------
// Local state: per-thread reusable buffers (no session management)
// ---------------------------------------------------------------------------
struct MergePairsLocalState : public FunctionLocalState {
	explicit MergePairsLocalState(std::shared_ptr<MergePairsSession> session_p) : session(std::move(session_p)) {
	}
	std::shared_ptr<MergePairsSession> session;
	std::string fwd_qual_ascii;
	std::string rev_qual_ascii;
};

static unique_ptr<FunctionLocalState>
MergePairsInitLocalState(ExpressionState &state, const BoundFunctionExpression &expr, FunctionData *bind_data_p) {
	auto &data = bind_data_p->Cast<MergePairsBindData>();

	// Ensure vsearch session is initialized (init-once across all threads)
	data.session->EnsureInit(data.minovlen, data.maxdiffs, data.maxdiffpct, data.maxee, data.minlen, data.maxlen);

	return make_uniq<MergePairsLocalState>(data.session);
}

// ---------------------------------------------------------------------------
// Shared type helpers
// ---------------------------------------------------------------------------
static LogicalType QualType() {
	return LogicalType::LIST(LogicalType::UTINYINT);
}

// 4-arg: fwd_seq, fwd_qual, rev_seq, rev_qual
static vector<LogicalType> FourArgTypes() {
	return {LogicalType::VARCHAR, QualType(), LogicalType::VARCHAR, QualType()};
}

// 10-arg: 4 inputs + minovlen, maxdiffs, maxdiffpct, maxee, minlen, maxlen
static vector<LogicalType> TenArgTypes() {
	return {LogicalType::VARCHAR, QualType(),           LogicalType::VARCHAR, QualType(),
	        LogicalType::INTEGER, LogicalType::INTEGER, LogicalType::DOUBLE,  LogicalType::DOUBLE,
	        LogicalType::INTEGER, LogicalType::INTEGER};
}

static LogicalType MergePairsReturnType() {
	return LogicalType::STRUCT({{"merged", LogicalType::BOOLEAN},
	                            {"sequence", LogicalType::VARCHAR},
	                            {"quality", QualType()},
	                            {"ee_merged", LogicalType::DOUBLE},
	                            {"ee_fwd", LogicalType::DOUBLE},
	                            {"ee_rev", LogicalType::DOUBLE},
	                            {"fwd_errors", LogicalType::INTEGER},
	                            {"rev_errors", LogicalType::INTEGER},
	                            {"overlap", LogicalType::INTEGER}});
}

// ---------------------------------------------------------------------------
// Execute (shared by both overloads — first 4 args are the same)
// ---------------------------------------------------------------------------
static void MergePairsExecute(DataChunk &args, ExpressionState &state, Vector &result) {
	auto &lstate = ExecuteFunctionState::GetFunctionState(state)->Cast<MergePairsLocalState>();

	// Input vectors (first 4 args only)
	UnifiedVectorFormat fwd_seq_data, fwd_qual_data, rev_seq_data, rev_qual_data;
	args.data[0].ToUnifiedFormat(fwd_seq_data);
	args.data[1].ToUnifiedFormat(fwd_qual_data);
	args.data[2].ToUnifiedFormat(rev_seq_data);
	args.data[3].ToUnifiedFormat(rev_qual_data);

	auto fwd_seq_ptr = UnifiedVectorFormat::GetData<string_t>(fwd_seq_data);
	auto rev_seq_ptr = UnifiedVectorFormat::GetData<string_t>(rev_seq_data);

	// Output struct entries
	auto &entries = StructVector::GetEntries(result);
	auto merged_data = FlatVector::GetDataMutable<bool>(entries[0]);
	auto &seq_vec = entries[1];
	auto &qual_list_vec = entries[2]; // LIST(UTINYINT)
	auto ee_merged_data = FlatVector::GetDataMutable<double>(entries[3]);
	auto ee_fwd_data = FlatVector::GetDataMutable<double>(entries[4]);
	auto ee_rev_data = FlatVector::GetDataMutable<double>(entries[5]);
	auto fwd_errors_data = FlatVector::GetDataMutable<int32_t>(entries[6]);
	auto rev_errors_data = FlatVector::GetDataMutable<int32_t>(entries[7]);
	auto overlap_data = FlatVector::GetDataMutable<int32_t>(entries[8]);

	// Quality output: LIST(UTINYINT) managed via ListVector
	auto qual_list_entries = FlatVector::GetDataMutable<list_entry_t>(qual_list_vec);
	idx_t qual_child_offset = ListVector::GetListSize(qual_list_vec);

	// Reusable buffers
	std::string fwd_seq_buf, rev_seq_buf;

	for (idx_t i = 0; i < args.size(); i++) {
		auto fi = fwd_seq_data.sel->get_index(i);
		auto fqi = fwd_qual_data.sel->get_index(i);
		auto rsi = rev_seq_data.sel->get_index(i);
		auto rqi = rev_qual_data.sel->get_index(i);

		// NULL if any input is NULL
		if (!fwd_seq_data.validity.RowIsValid(fi) || !fwd_qual_data.validity.RowIsValid(fqi) ||
		    !rev_seq_data.validity.RowIsValid(rsi) || !rev_qual_data.validity.RowIsValid(rqi)) {
			SetStructRowNull(result, i);
			qual_list_entries[i].offset = qual_child_offset;
			qual_list_entries[i].length = 0;
			continue;
		}

		fwd_seq_buf.assign(fwd_seq_ptr[fi].GetData(), fwd_seq_ptr[fi].GetSize());
		rev_seq_buf.assign(rev_seq_ptr[rsi].GetData(), rev_seq_ptr[rsi].GetSize());

		// Convert LIST(UTINYINT) Phred scores to ASCII quality strings
		const uint8_t *fwd_qual_ptr;
		const uint8_t *rev_qual_ptr;
		idx_t fwd_qual_len, rev_qual_len;
		GetListUInt8Slice(args.data[1], fwd_qual_data, i, fwd_qual_ptr, fwd_qual_len);
		GetListUInt8Slice(args.data[3], rev_qual_data, i, rev_qual_ptr, rev_qual_len);

		// vsearch reads one quality score per base of the sequence: a shorter list
		// would be read past its end, a longer one silently cut.
		if (fwd_qual_len != fwd_seq_buf.size()) {
			throw InvalidInputException("merge_pairs_vsearch: forward read has %llu bases but %llu quality scores",
			                            fwd_seq_buf.size(), fwd_qual_len);
		}
		if (rev_qual_len != rev_seq_buf.size()) {
			throw InvalidInputException("merge_pairs_vsearch: reverse read has %llu bases but %llu quality scores",
			                            rev_seq_buf.size(), rev_qual_len);
		}

		CheckMergeQualities(fwd_qual_ptr, fwd_qual_len);
		CheckMergeQualities(rev_qual_ptr, rev_qual_len);

		lstate.fwd_qual_ascii = miint::encode_quality_ascii(fwd_qual_ptr, fwd_qual_len);
		lstate.rev_qual_ascii = miint::encode_quality_ascii(rev_qual_ptr, rev_qual_len);

		// Call vsearch merge. merge() does not throw: an out-of-range quality
		// comes back in mr.error.
		auto &session = *lstate.session;
		MergeResult mr =
		    session.merger->merge(session.params,
		                          MergeInput {View<char>(fwd_seq_buf.data(), fwd_seq_buf.size()),
		                                      View<char>(lstate.fwd_qual_ascii.data(), lstate.fwd_qual_ascii.size())},
		                          MergeInput {View<char>(rev_seq_buf.data(), rev_seq_buf.size()),
		                                      View<char>(lstate.rev_qual_ascii.data(), lstate.rev_qual_ascii.size())});
		// A quality outside qmin-qmax, which the CLI stops on. CheckMergeQualities
		// refuses anything over 93 first, so this is defensive.
		if (mr.error == MergeError::quality_above_qmax) {
			throw InvalidInputException("merge_pairs_vsearch: quality %d is above the maximum of %d", mr.error_value,
			                            MERGE_QMAX);
		}
		if (mr.error == MergeError::quality_below_qmin) {
			throw InvalidInputException("merge_pairs_vsearch: quality %d is below the minimum of 0", mr.error_value);
		}

		merged_data[i] = mr.merged;
		if (mr.merged) {
			FlatVector::GetDataMutable<string_t>(seq_vec)[i] =
			    StringVector::AddString(seq_vec, mr.sequence.data(), mr.merged_length);

			// Write merged quality as LIST(UTINYINT) using QualScore::write_decoded
			ListVector::Reserve(qual_list_vec, qual_child_offset + mr.merged_length);
			auto &qual_child = ListVector::GetChildMutable(qual_list_vec);
			auto qual_child_data = FlatVector::GetDataMutable<uint8_t>(qual_child);
			qual_list_entries[i].offset = qual_child_offset;
			qual_list_entries[i].length = mr.merged_length;
			miint::QualScore merged_qual(mr.quality);
			merged_qual.write_decoded(qual_child_data + qual_child_offset);
			qual_child_offset += mr.merged_length;
			ListVector::SetListSize(qual_list_vec, qual_child_offset);

			ee_merged_data[i] = mr.ee_merged;
			ee_fwd_data[i] = mr.ee_fwd;
			ee_rev_data[i] = mr.ee_rev;
			fwd_errors_data[i] = mr.fwd_errors;
			rev_errors_data[i] = mr.rev_errors;
			overlap_data[i] = mr.overlap_length;
		} else {
			FlatVector::GetDataMutable<string_t>(seq_vec)[i] = StringVector::AddString(seq_vec, "", 0);
			qual_list_entries[i].offset = qual_child_offset;
			qual_list_entries[i].length = 0;
			ee_merged_data[i] = 0.0;
			ee_fwd_data[i] = 0.0;
			ee_rev_data[i] = 0.0;
			fwd_errors_data[i] = 0;
			rev_errors_data[i] = 0;
			overlap_data[i] = 0;
		}
	}
}

// ---------------------------------------------------------------------------
// Register
// ---------------------------------------------------------------------------
void MergePairsFunction::Register(ExtensionLoader &loader) {
	ScalarFunctionSet function_set("merge_pairs_vsearch");

	// 4-arg: merge_pairs(fwd_seq, fwd_qual, rev_seq, rev_qual)
	ScalarFunction merge_4arg("merge_pairs_vsearch", FourArgTypes(), MergePairsReturnType(), MergePairsExecute);
	merge_4arg.SetNullHandling(FunctionNullHandling::SPECIAL_HANDLING);
	merge_4arg.SetBindCallback([](BindScalarFunctionInput &input) {
		auto &fn = input.GetBoundFunction();
		fn.SetReturnType(MergePairsReturnType());
		return unique_ptr<FunctionData>(MergePairsBindData::Defaults().release());
	});
	merge_4arg.SetInitStateCallback(MergePairsInitLocalState);
	function_set.AddFunction(merge_4arg);

	// 10-arg: merge_pairs(fwd_seq, fwd_qual, rev_seq, rev_qual,
	//                      minovlen, maxdiffs, maxdiffpct, maxee, minlen, maxlen)
	ScalarFunction merge_10arg("merge_pairs_vsearch", TenArgTypes(), MergePairsReturnType(), MergePairsExecute);
	merge_10arg.SetNullHandling(FunctionNullHandling::SPECIAL_HANDLING);
	merge_10arg.SetBindCallback([](BindScalarFunctionInput &input) {
		auto &ctx = input.GetClientContext();
		auto &fn = input.GetBoundFunction();
		auto &args = input.GetArguments();
		fn.SetReturnType(MergePairsReturnType());
		return unique_ptr<FunctionData>(MergePairsBindData::FromArgs10(ctx, args).release());
	});
	merge_10arg.SetInitStateCallback(MergePairsInitLocalState);
	function_set.AddFunction(merge_10arg);

	function_set.SetFallible();
	loader.RegisterFunction(function_set);
}

} // namespace duckdb
