#include "hypothesis_tests_function.hpp"

#include "absquant.hpp"
#include "effect_sizes.hpp"
#include "alignment_functions_internal.hpp"
#include "function_reference.hpp"
#include "hypothesis_tests.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/types/vector.hpp"
#include "duckdb/common/vector/flat_vector.hpp"
#include "duckdb/common/vector/list_vector.hpp"
#include "duckdb/common/vector/struct_vector.hpp"
#include "duckdb/main/client_context.hpp"
#include "duckdb/parallel/task_scheduler.hpp"

#include <algorithm>
#include <cmath>

namespace duckdb {

// Scalar functions over DOUBLE lists, reproducing scipy.stats; the statistics live in
// miint::stats (src/hypothesis_tests.cpp), and this is the DuckDB glue.
//
// NULLs follow ks_2samp. A NULL list or a NULL alternative gives NULL. NULL elements
// are dropped: from a sample in the two-sample tests, and with their partner in the
// paired ones (kTests[].paired, and linregress), whose lists must be the same length.
// Too few values left -- an empty sample, or fewer than two pairs for a correlation --
// also gives NULL, since the test is undefined rather than insignificant. NaN is an
// error: it has no rank, and dropping it silently would change the n a p-value is
// computed against. The alternative is validated before the NULL checks, so a typo is
// reported on a row whose stored data is NULL (a literal NULL argument folds the call
// to NULL before it runs).

namespace {

using miint::stats::Alternative;
using miint::stats::TestResult;

struct ListInput {
	UnifiedVectorFormat list;
	UnifiedVectorFormat child;
	const list_entry_t *entries;
	const double *values;

	explicit ListInput(Vector &vector) {
		vector.ToUnifiedFormat(list);
		ListVector::GetChildMutable(vector).ToUnifiedFormat(child);
		entries = UnifiedVectorFormat::GetData<list_entry_t>(list);
		values = UnifiedVectorFormat::GetData<double>(child);
	}
	bool IsNull(idx_t row) const {
		return !list.validity.RowIsValid(list.sel->get_index(row));
	}
	const list_entry_t &Entry(idx_t row) const {
		return entries[list.sel->get_index(row)];
	}
	//! The element, or false if it is NULL.
	bool Get(idx_t offset, double &out) const {
		const auto ci = child.sel->get_index(offset);
		if (!child.validity.RowIsValid(ci)) {
			return false;
		}
		out = values[ci];
		return true;
	}
};

void RejectNaN(double value, const char *function, const char *argument) {
	if (std::isnan(value)) {
		throw InvalidInputException("%s: %s contains NaN", function, argument);
	}
}

//! The non-NULL elements of one list.
void CollectSample(const ListInput &input, idx_t row, const char *function, const char *argument,
                   std::vector<double> &out) {
	CollectNonNullDoubles(input.list, input.child, row, out);
	for (double value : out) {
		RejectNaN(value, function, argument);
	}
}

//! The pairs of two equal-length lists in which neither element is NULL.
void CollectPairs(const ListInput &x_input, const ListInput &y_input, idx_t row, const char *function,
                  std::vector<double> &x, std::vector<double> &y) {
	x.clear();
	y.clear();
	const auto &xe = x_input.Entry(row);
	const auto &ye = y_input.Entry(row);
	if (xe.length != ye.length) {
		throw InvalidInputException("%s: x and y must be the same length, got %llu and %llu", function,
		                            static_cast<unsigned long long>(xe.length),
		                            static_cast<unsigned long long>(ye.length));
	}
	double xv, yv;
	for (idx_t k = 0; k < xe.length; k++) {
		const bool x_valid = x_input.Get(xe.offset + k, xv);
		const bool y_valid = y_input.Get(ye.offset + k, yv);
		if (x_valid) {
			RejectNaN(xv, function, "x");
		}
		if (y_valid) {
			RejectNaN(yv, function, "y");
		}
		if (x_valid && y_valid) {
			x.push_back(xv);
			y.push_back(yv);
		}
	}
}

struct TestSpec {
	const char *name;
	bool paired;
	idx_t min_n; // fewer values (per sample, or pairs) than this gives NULL
	TestResult (*run)(const std::vector<double> &, const std::vector<double> &, Alternative);
};

const TestSpec kTests[] = {
    {"mann_whitney_u", false, 1, miint::stats::MannWhitneyU},
    {"ttest_ind", false, 1, miint::stats::TTestInd},
    {"wilcoxon_signed_rank", true, 1, miint::stats::WilcoxonSignedRank},
    {"pearson_r", true, 2, miint::stats::PearsonR},
    {"spearman_r", true, 2, miint::stats::SpearmanR},
};

void RunTest(const TestSpec &spec, DataChunk &args, Vector &result) {
	const idx_t count = args.size();
	const ListInput x_input(args.data[0]);
	const ListInput y_input(args.data[1]);
	const bool has_alternative = args.ColumnCount() >= 3;
	UnifiedVectorFormat alt_fmt;
	if (has_alternative) {
		args.data[2].ToUnifiedFormat(alt_fmt);
	}
	const auto alt_values = has_alternative ? UnifiedVectorFormat::GetData<string_t>(alt_fmt) : nullptr;

	auto &entries = StructVector::GetEntries(result);
	auto statistic_data = FlatVector::GetDataMutable<double>(entries[0]);
	auto pvalue_data = FlatVector::GetDataMutable<double>(entries[1]);

	std::vector<double> x, y;
	Alternative alternative = Alternative::TwoSided;
	string_t parsed_from;
	bool parsed = false;
	try {
		for (idx_t i = 0; i < count; i++) {
			bool alternative_null = false;
			if (has_alternative) {
				const auto ai = alt_fmt.sel->get_index(i);
				if (!alt_fmt.validity.RowIsValid(ai)) {
					alternative_null = true;
				} else if (!parsed || !(alt_values[ai] == parsed_from)) {
					// usually one constant: parse it again only when it changes
					alternative = miint::stats::ParseAlternative(alt_values[ai].GetString(), spec.name);
					parsed_from = alt_values[ai];
					parsed = true;
				}
			}
			if (alternative_null || x_input.IsNull(i) || y_input.IsNull(i)) {
				SetStructRowNull(result, i);
				continue;
			}
			if (spec.paired) {
				CollectPairs(x_input, y_input, i, spec.name, x, y);
			} else {
				CollectSample(x_input, i, spec.name, "x", x);
				CollectSample(y_input, i, spec.name, "y", y);
			}
			if (x.size() < spec.min_n || y.size() < spec.min_n) {
				SetStructRowNull(result, i);
				continue;
			}
			const auto r = spec.run(x, y, alternative);
			statistic_data[i] = r.statistic;
			pvalue_data[i] = r.pvalue;
		}
	} catch (const miint::InvalidInputException &e) {
		throw InvalidInputException("%s", e.what());
	}
}

template <size_t I>
void TestScalarFunction(DataChunk &args, ExpressionState &, Vector &result) {
	RunTest(kTests[I], args, result);
}

const scalar_function_t kTestFunctions[] = {TestScalarFunction<0>, TestScalarFunction<1>, TestScalarFunction<2>,
                                            TestScalarFunction<3>, TestScalarFunction<4>};
static_assert(sizeof(kTestFunctions) / sizeof(kTestFunctions[0]) == sizeof(kTests) / sizeof(kTests[0]),
              "one function per test");

// linregress(x, y) -> the six fields scipy.stats.linregress returns

LogicalType LinregressType() {
	return LogicalType::STRUCT({{"slope", LogicalType::DOUBLE},
	                            {"intercept", LogicalType::DOUBLE},
	                            {"rvalue", LogicalType::DOUBLE},
	                            {"pvalue", LogicalType::DOUBLE},
	                            {"stderr", LogicalType::DOUBLE},
	                            {"intercept_stderr", LogicalType::DOUBLE}});
}

void LinregressScalarFunction(DataChunk &args, ExpressionState &, Vector &result) {
	const ListInput x_input(args.data[0]);
	const ListInput y_input(args.data[1]);
	auto &entries = StructVector::GetEntries(result);
	double *fields[6];
	for (idx_t f = 0; f < 6; f++) {
		fields[f] = FlatVector::GetDataMutable<double>(entries[f]);
	}
	std::vector<double> x, y;
	for (idx_t i = 0; i < args.size(); i++) {
		if (x_input.IsNull(i) || y_input.IsNull(i)) {
			SetStructRowNull(result, i);
			continue;
		}
		CollectPairs(x_input, y_input, i, "linregress", x, y);
		// fewer than two pairs, or a constant x (scipy raises), has no fitted line; any
		// other fit keeps its fields, NaN where scipy's are (a constant y has slope 0
		// and NaN r, p-value and standard errors)
		const auto fit = miint::absquant::Linregress(x, y);
		if (x.size() < 2 || !fit.line) {
			SetStructRowNull(result, i);
			continue;
		}
		const double values[6] = {fit.slope, fit.intercept, fit.rvalue, fit.pvalue, fit.stderr_, fit.intercept_stderr};
		for (idx_t f = 0; f < 6; f++) {
			fields[f][i] = values[f];
		}
	}
}

// fdr_bh(p) -> the Benjamini-Hochberg adjusted p-values, in order; NULLs stay NULL

void FdrBhScalarFunction(DataChunk &args, ExpressionState &, Vector &result) {
	const ListInput input(args.data[0]);
	const idx_t count = args.size();
	auto list_entries = FlatVector::GetDataMutable<list_entry_t>(result);
	std::vector<double> child_values;
	std::vector<bool> child_valid;
	std::vector<double> p;
	std::vector<idx_t> position;
	try {
		for (idx_t i = 0; i < count; i++) {
			list_entries[i].offset = child_values.size();
			list_entries[i].length = 0;
			if (input.IsNull(i)) {
				FlatVector::SetNull(result, i, true);
				continue;
			}
			const auto &entry = input.Entry(i);
			p.clear();
			position.clear();
			double value;
			for (idx_t k = 0; k < entry.length; k++) {
				if (input.Get(entry.offset + k, value)) {
					p.push_back(value);
					position.push_back(k);
				}
			}
			const auto q = miint::stats::FdrBh(p);
			const idx_t base = child_values.size();
			child_values.resize(base + entry.length, 0.0);
			child_valid.resize(base + entry.length, false);
			for (idx_t j = 0; j < q.size(); j++) {
				child_values[base + position[j]] = q[j];
				child_valid[base + position[j]] = true;
			}
			list_entries[i].length = entry.length;
		}
	} catch (const miint::InvalidInputException &e) {
		throw InvalidInputException("%s", e.what());
	}
	ListVector::Reserve(result, child_values.size());
	ListVector::SetListSize(result, child_values.size());
	auto &child = ListVector::GetChildMutable(result);
	auto child_data = FlatVector::GetDataMutable<double>(child);
	auto &child_validity = FlatVector::ValidityMutable(child);
	for (idx_t j = 0; j < child_values.size(); j++) {
		child_data[j] = child_values[j];
		child_validity.Set(j, child_valid[j]);
	}
}

// cliffs_delta, paired_cohens_d, icc_2_1 (x, y [, n_bootstrap, seed [, confidence]])
//   -> STRUCT(estimate, ci_low, ci_high)
//
// NULLs as the tests above: a NULL argument gives NULL, NULL elements are dropped (with
// their partner in the paired ones), NaN is an error, and too few values -- an empty
// sample, no pairs, or fewer than 3 pairs for ICC -- gives NULL. Without n_bootstrap, or
// with 0, the interval is NULL: no resampling is run.

LogicalType EffectSizeType() {
	return LogicalType::STRUCT(
	    {{"estimate", LogicalType::DOUBLE}, {"ci_low", LogicalType::DOUBLE}, {"ci_high", LogicalType::DOUBLE}});
}

struct EffectSpec {
	const char *name;
	bool paired;
	idx_t min_n;
	miint::stats::EffectSize (*run)(const std::vector<double> &, const std::vector<double> &,
	                                const miint::stats::BootstrapOptions &);
};

const EffectSpec kEffects[] = {
    {"cliffs_delta", false, 1, miint::stats::CliffsDelta},
    {"paired_cohens_d", true, 1, miint::stats::PairedCohensD},
    {"icc_2_1", true, 3, miint::stats::Icc21},
};

void RunEffect(const EffectSpec &spec, DataChunk &args, Vector &result, int threads) {
	const idx_t count = args.size();
	const ListInput x_input(args.data[0]);
	const ListInput y_input(args.data[1]);
	const idx_t n_args = args.ColumnCount();
	UnifiedVectorFormat n_fmt, seed_fmt, confidence_fmt;
	if (n_args >= 4) {
		args.data[2].ToUnifiedFormat(n_fmt);
		args.data[3].ToUnifiedFormat(seed_fmt);
	}
	if (n_args >= 5) {
		args.data[4].ToUnifiedFormat(confidence_fmt);
	}
	auto &entries = StructVector::GetEntries(result);
	auto estimate = FlatVector::GetDataMutable<double>(entries[0]);
	auto ci_low = FlatVector::GetDataMutable<double>(entries[1]);
	auto ci_high = FlatVector::GetDataMutable<double>(entries[2]);

	std::vector<double> x, y;
	try {
		for (idx_t i = 0; i < count; i++) {
			miint::stats::BootstrapOptions options;
			options.threads = threads;
			bool null_argument = x_input.IsNull(i) || y_input.IsNull(i);
			if (n_args >= 4) {
				const auto ni = n_fmt.sel->get_index(i);
				const auto si = seed_fmt.sel->get_index(i);
				if (!n_fmt.validity.RowIsValid(ni) || !seed_fmt.validity.RowIsValid(si)) {
					null_argument = true;
				} else {
					const auto n_bootstrap = UnifiedVectorFormat::GetData<int32_t>(n_fmt)[ni];
					if (n_bootstrap < 0) {
						throw InvalidInputException("%s: n_bootstrap must be at least 0, got %d", spec.name,
						                            n_bootstrap);
					}
					options.n_bootstrap = static_cast<uint32_t>(n_bootstrap);
					options.seed = UnifiedVectorFormat::GetData<int64_t>(seed_fmt)[si];
				}
			}
			if (n_args >= 5) {
				const auto ci = confidence_fmt.sel->get_index(i);
				if (!confidence_fmt.validity.RowIsValid(ci)) {
					null_argument = true;
				} else {
					options.confidence = UnifiedVectorFormat::GetData<double>(confidence_fmt)[ci];
				}
			}
			if (null_argument) {
				SetStructRowNull(result, i);
				continue;
			}
			if (spec.paired) {
				CollectPairs(x_input, y_input, i, spec.name, x, y);
			} else {
				CollectSample(x_input, i, spec.name, "x", x);
				CollectSample(y_input, i, spec.name, "y", y);
			}
			if (x.size() < spec.min_n || y.size() < spec.min_n) {
				SetStructRowNull(result, i);
				continue;
			}
			const auto r = spec.run(x, y, options);
			estimate[i] = r.estimate;
			if (options.n_bootstrap == 0) {
				FlatVector::SetNull(entries[1], i, true);
				FlatVector::SetNull(entries[2], i, true);
			} else {
				ci_low[i] = r.ci_low;
				ci_high[i] = r.ci_high;
			}
		}
	} catch (const miint::InvalidInputException &e) {
		throw InvalidInputException("%s", e.what());
	}
}

// the replicates run on the database's threads; the interval does not depend on it
template <size_t I>
void EffectScalarFunction(DataChunk &args, ExpressionState &state, Vector &result) {
	const auto threads = TaskScheduler::GetScheduler(state.GetContext()).NumberOfThreads();
	RunEffect(kEffects[I], args, result, static_cast<int>(std::max<int32_t>(1, threads)));
}

const scalar_function_t kEffectFunctions[] = {EffectScalarFunction<0>, EffectScalarFunction<1>,
                                              EffectScalarFunction<2>};
static_assert(sizeof(kEffectFunctions) / sizeof(kEffectFunctions[0]) == sizeof(kEffects) / sizeof(kEffects[0]),
              "one function per effect size");

} // namespace

void HypothesisTestsFunctions::Register(ExtensionLoader &loader) {
	const auto list_double = LogicalType::LIST(LogicalType::DOUBLE);

	for (size_t t = 0; t < sizeof(kTests) / sizeof(kTests[0]); t++) {
		const char *name = kTests[t].name;
		ScalarFunctionSet set(name);
		ScalarFunction two(name, {list_double, list_double}, StatisticPvalueType(), kTestFunctions[t]);
		ScalarFunction three(name, {list_double, list_double, LogicalType::VARCHAR}, StatisticPvalueType(),
		                     kTestFunctions[t]);
		set.AddFunction(two);
		set.AddFunction(three);
		set.SetFallible();
		::miint::reference::Register(loader, std::move(set));
	}

	for (size_t e = 0; e < sizeof(kEffects) / sizeof(kEffects[0]); e++) {
		const char *name = kEffects[e].name;
		ScalarFunctionSet set(name);
		set.AddFunction(ScalarFunction(name, {list_double, list_double}, EffectSizeType(), kEffectFunctions[e]));
		// volatile: a negative seed draws a different bootstrap every call, which must
		// not be folded into a constant or shared between rows
		ScalarFunction seeded(name, {list_double, list_double, LogicalType::INTEGER, LogicalType::BIGINT},
		                      EffectSizeType(), kEffectFunctions[e]);
		seeded.SetVolatile();
		set.AddFunction(seeded);
		ScalarFunction with_confidence(
		    name, {list_double, list_double, LogicalType::INTEGER, LogicalType::BIGINT, LogicalType::DOUBLE},
		    EffectSizeType(), kEffectFunctions[e]);
		with_confidence.SetVolatile();
		set.AddFunction(with_confidence);
		set.SetFallible();
		::miint::reference::Register(loader, std::move(set));
	}

	ScalarFunction linregress("linregress", {list_double, list_double}, LinregressType(), LinregressScalarFunction);
	linregress.SetFallible();
	::miint::reference::Register(loader, std::move(linregress));

	ScalarFunction fdr_bh("fdr_bh", {list_double}, list_double, FdrBhScalarFunction);
	fdr_bh.SetFallible();
	::miint::reference::Register(loader, std::move(fdr_bh));

	::miint::reference::Register(loader, ScalarFunction("normal_quantile", {LogicalType::DOUBLE}, LogicalType::DOUBLE,
	                                                    [](DataChunk &args, ExpressionState &, Vector &result) {
		                                                    UnaryExecutor::Execute<double, double>(
		                                                        args.data[0], result, args.size(), [](double q) {
			                                                        return miint::stats::NormalQuantile(q);
		                                                        });
	                                                    }));
	::miint::reference::Register(
	    loader, ScalarFunction("student_t_quantile", {LogicalType::DOUBLE, LogicalType::DOUBLE}, LogicalType::DOUBLE,
	                           [](DataChunk &args, ExpressionState &, Vector &result) {
		                           BinaryExecutor::Execute<double, double, double>(
		                               args.data[0], args.data[1], result, args.size(),
		                               [](double q, double df) { return miint::stats::StudentTQuantile(q, df); });
	                           }));
}

} // namespace duckdb
