#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace miint {

// One node in a taxon's lineage (an ancestor, or the query taxon itself).
struct TaxonNode {
	int64_t taxid;
	std::string name;
	std::string rank;
};

// A rank-collapsed lineage for one query taxon. This is the shared schema emitted
// by both read_ncbi_lineage (online) and the taxonomy_lineage macro (offline over
// a taxdump tree) so the two are drop-in interchangeable. `tax_class` / `tax_order`
// back the SQL columns "class" / "order" (reserved words).
struct Lineage {
	int64_t taxid;    // the query taxon
	std::string name; // its scientific name
	std::string rank; // its rank
	std::string domain;
	std::string phylum;
	std::string tax_class;
	std::string tax_order;
	std::string family;
	std::string genus;
	std::string species;
	std::string strain;
	std::string lineage; // formatted: d__..;p__..;c__..;o__..;f__..;g__..;s__..[;t__..]

	// Retired taxids that NCBI has merged into this (current) taxon, from the
	// <AkaTaxIds> block of a taxonomy efetch. NOT part of the output schema — used
	// only so read_ncbi_lineage can recognise a requested-but-merged taxid as
	// resolved rather than reporting it as omitted. Empty for the offline path.
	std::vector<int64_t> aka_taxids;
};

// The eight rank columns of the shared lineage schema, shallowest first: each column's
// name, the letter it carries in a prefixed lineage string ("d__", "p__", ...), and the
// Lineage field that holds it. Everything in C++ that names, writes or formats the rank
// columns goes through this table. The taxonomy_lineage SQL macro maps ranks through it
// with lineage_rank, but names the columns itself.
struct LineageRank {
	const char *column;
	char letter;
	std::string Lineage::*field;
};
inline constexpr std::array<LineageRank, 8> kLineageRanks = {{{"domain", 'd', &Lineage::domain},
                                                              {"phylum", 'p', &Lineage::phylum},
                                                              {"class", 'c', &Lineage::tax_class},
                                                              {"order", 'o', &Lineage::tax_order},
                                                              {"family", 'f', &Lineage::family},
                                                              {"genus", 'g', &Lineage::genus},
                                                              {"species", 's', &Lineage::species},
                                                              {"strain", 't', &Lineage::strain}}};

// The number of rank columns.
inline constexpr size_t kRanks = kLineageRanks.size();

// Ranks (kLineageRanks indexes) code reads by name. A species name is a genus part, then the rest
// of the name after a space. A strain names one genome or a few, so decoration gives it only to a
// clade whose informative tips all carry it; promotion never moves it, and recovery never renames
// it.
inline constexpr size_t kGenusRank = 5;
inline constexpr size_t kSpeciesRank = 6;
inline constexpr size_t kStrainRank = kRanks - 1;
static_assert(kLineageRanks[kGenusRank].letter == 'g', "kGenusRank is the genus");
static_assert(kLineageRanks[kSpeciesRank].letter == 's', "kSpeciesRank is the species");
static_assert(kLineageRanks[kStrainRank].letter == 't', "kStrainRank is the strain");

// One value per rank column, in kLineageRanks order; nullopt is a missing rank.
using LineageRanks = std::array<std::optional<std::string>, kRanks>;

// ASCII whitespace. Lineage fields are trimmed of it, and a rank name may contain it
// ("Escherichia coli") but may not start or end with it.
bool IsLineageSpace(char c);

// Whether `name` starts with a rank prefix: a lowercase letter and two underscores, as in
// "p__Bacillota". A rank name never does; one that does kept a prefix it should have lost.
bool StartsWithRankPrefix(std::string_view name);

// Parse a prefixed lineage string ("d__A; p__B" or miint's "d__A;p__B") into the rank
// columns. Each ';'-separated field, trimmed, is <letter>__<name> with the letter
// matching its position; an empty name is a missing rank and absent trailing fields are
// missing. `domain_letter` ('d' or 'k') is the only letter accepted for the domain. With
// `allow_subset` the lineage may start at any rank ("c__A; o__B", as in a decorated tree's
// internal node label): the first field's letter picks its rank, the ranks above it are
// missing, and each later field carries the next rank's letter.
// Throws std::invalid_argument on anything else, including a name with leading
// whitespace or one that itself looks prefixed. Gaps are not checked here.
LineageRanks ParseLineageString(std::string_view lineage, char domain_letter = 'd', bool allow_subset = false);

// The rank column an NCBI rank collapses into. Both the legacy "superkingdom" and the
// newer "domain" collapse into domain; the other seven standard ranks into their
// like-named column. Everything else (clade, subspecies, no rank, ...) returns nullptr
// and is not collapsed.
const LineageRank *FindRankColumn(std::string_view ncbi_rank);

// Collapse a set of ancestors plus the query taxon into the standard ranks and the
// formatted lineage string.
Lineage CollapseLineage(int64_t taxid, const std::string &name, const std::string &rank,
                        const std::vector<TaxonNode> &ancestors);

// Parse NCBI taxonomy efetch XML (a <TaxaSet> of top-level <Taxon> elements, each
// with a nested <LineageEx>) into one collapsed Lineage per query taxon, in order.
std::vector<Lineage> ParseTaxonomyXML(const std::string &xml);

} // namespace miint
