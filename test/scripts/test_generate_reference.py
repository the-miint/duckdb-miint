"""Tests for scripts/generate-reference.py: the fragment grammar, `check`, `build` and `docs`.

The fragments under src/reference/ are the single source of the function reference: the build
compiles them into the extension (.manual, duckdb_functions()) and `docs` writes them into the
topic pages. These tests hold the generator to the fragment grammar and to check's invariants
(docs/internals/architecture.md, "Documenting a new public function"), so a fragment that would
publish a wrong URL, a name documented twice, or a stale page fails in CI instead of on the site.

Run from the repository root:

    python -m unittest discover -s test/scripts -p test_generate_reference.py
"""

import importlib.util
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SCRIPT = REPO / "scripts" / "generate-reference.py"
ROOT_URL = "https://the-miint.github.io/duckdb-miint"
# `docs` fills a page's section with its fragment, marker lines removed.
MARKER_LINE = re.compile(r"^<!-- manual:.* -->\n", re.MULTILINE)


def load_generator():
    spec = importlib.util.spec_from_file_location("generate_reference", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GEN = load_generator()

# The first heading of each published section, with the URL it was published under before URLs were derived from
# headings. Derived URLs must not move: .manual prints them, and pages outside the repository link to them.
ORACLE = [
    (
        "reading",
        "#### `parse_gff_attributes(kvp_string)`",
        "/reading/#parse_gff_attributeskvp_string",
    ),
    ("gene_prediction", "## Writing Prodigal's FASTA", "/gene_prediction/#writing-prodigals-fasta"),
    ("reading", "#### `read_alignment_header(path)`", "/reading/#read_alignment_headerpath"),
    ("reading", "### SAM and BAM", "/reading/#sam-and-bam"),
    ("reading", "### FASTA and FASTQ", "/reading/#fasta-and-fastq"),
    ("reading", "### PAF", "/reading/#paf"),
    ("reading", "#### `read_sequences_sam(filename)`", "/reading/#read_sequences_samfilename"),
    ("taxonomy", "### Decoration diagnostics", "/taxonomy/#decoration-diagnostics"),
    ("taxonomy", "### Decoration scores", "/taxonomy/#decoration-scores"),
    ("taxonomy", "### Decorate with a taxonomy", "/taxonomy/#decorate-with-a-taxonomy"),
    ("phylogeny", "### Name-holders", "/phylogeny/#name-holders"),
    ("taxonomy", "### Lineages from a labeled tree", "/taxonomy/#lineages-from-a-labeled-tree"),
    ("phylogeny", "### Promote to multifurcation", "/phylogeny/#promote-to-multifurcation"),
    ("phylogeny", "### Reroot", "/phylogeny/#reroot"),
    ("insdc_ena", "### INSDC Accession Kind", "/insdc_ena/#insdc-accession-kind"),
]

TOC = """# duckdb-miint

Start with [installation](installation.md).

## Reading & writing

- [Reading](reading.md) - read files
- [Writing](writing.md) - write files
"""

READ_THING = """<!-- manual:names read_thing read_thing_alias -->
<!-- manual:also writing -->
### Read a thing

<!-- manual:summary -->
Read things into a table.

<!-- manual:example -->
```sql
SELECT * FROM read_thing('x.thing');
```

Use `read_thing` for files with any suffix.

<!-- manual:parameters -->
#### Thing parameters

| Parameter | Type |
|---|---|
| `x` | VARCHAR |

<!-- manual:notes -->
#### Thing notes

Notes about things.
"""

COPY_THING = """<!-- manual:kind copy -->
<!-- manual:names thing -->
### THING

<!-- manual:summary -->
Write query results to THING files.

<!-- manual:example -->
```sql
COPY (SELECT 1 AS x) TO 'x.thing' (FORMAT THING);
```
"""

# A fragment whose names a build registers only when it includes these libraries, as miint_versions() names them.
READ_THING_REQUIRES = READ_THING.replace(
    "<!-- manual:also writing -->\n", "<!-- manual:also writing -->\n<!-- manual:requires hmmer easel -->\n"
)

# Valid in every way but its file name, which a C++ identifier cannot be.
BAD_STEM_FRAGMENT = """<!-- manual:names read_thing_two -->
### Read thing two

<!-- manual:summary -->
Read a second thing.

<!-- manual:example -->
```sql
SELECT 2;
```
"""

# A concept documents neither a function nor a COPY format, so it needs no example.
CONCEPT_THING = """<!-- manual:kind concept -->
### About things

<!-- manual:summary -->
How things are organized.
"""

READING_PAGE = "# Reading data\n\n<!-- manual:summary -->\nRead files into tables.\n"
WRITING_PAGE = "# Writing data\n\n<!-- manual:summary -->\nWrite tables to files.\n"


def strip_markers(fragment):
    return MARKER_LINE.sub("", fragment)


def minimal_fragment(heading):
    return f"{heading}\n\n<!-- manual:summary -->\nA summary.\n\n" "<!-- manual:example -->\n```sql\nSELECT 1;\n```\n"


class TreeTestCase(unittest.TestCase):
    """A small, valid repository: two groups, a function fragment, a COPY fragment, a gap list."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.fragments = {
            "reading/read_thing.md": READ_THING,
            "writing/copy_thing.md": COPY_THING,
        }
        self.group_pages = {"reading/_page.md": READING_PAGE, "writing/_page.md": WRITING_PAGE}
        self.gaps = "other_fn\nzeta_fn\n"
        self.titles = {"reading": "Reading data", "writing": "Writing data"}
        self.placements = {"reading": ["read_thing"], "writing": ["copy_thing"]}
        self.page_extra = {"reading": "\n## Other reading\n\nMore text.\n", "writing": ""}

    def tearDown(self):
        self.tmp.cleanup()

    def fragment_by_stem(self):
        return {Path(path).stem: text for path, text in self.fragments.items()}

    def render_page(self, group, empty_sections=False):
        by_stem = self.fragment_by_stem()
        parts = [f"# {self.titles[group]}\n\nIntro.\n"]
        for stem in self.placements[group]:
            body = "" if empty_sections else strip_markers(by_stem.get(stem, ""))
            parts.append(f"\n<!-- BEGIN REFERENCE: {stem} -->\n{body}<!-- END REFERENCE: {stem} -->\n")
        parts.append(self.page_extra[group])
        return "".join(parts)

    def write(self, empty_sections=False):
        source = self.root / "src" / "reference"
        for path, text in {**self.fragments, **self.group_pages}.items():
            (source / path).parent.mkdir(parents=True, exist_ok=True)
            (source / path).write_text(text, encoding="utf-8")
        if self.gaps is not None:
            (source / "_undocumented.txt").write_text(self.gaps, encoding="utf-8")
        docs = self.root / "docs"
        docs.mkdir(parents=True, exist_ok=True)
        (docs / "table_of_contents.md").write_text(TOC, encoding="utf-8")
        for group in self.titles:
            (docs / f"{group}.md").write_text(self.render_page(group, empty_sections), encoding="utf-8")

    def run_generator(self, *args):
        return subprocess.run(
            [sys.executable, str(SCRIPT), "--root", str(self.root), *args],
            capture_output=True,
            text=True,
        )

    def assert_passes(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)

    def assert_fails(self, result, *needles):
        self.assertEqual(result.returncode, 1, result.stderr)
        for needle in needles:
            self.assertIn(needle, result.stderr)


class SlugTest(unittest.TestCase):
    def test_derived_urls_equal_the_manual_urls_they_replace(self):
        for group, heading, url in ORACLE:
            with self.subTest(heading=heading):
                fragment = GEN.parse_fragment(minimal_fragment(heading), group, "f")
                self.assertEqual(fragment.url, url)

    def test_slug_follows_the_sites_pymdownx_rule(self):
        # mkdocs.yml: pymdownx.slugs.slugify with case: lower. Punctuation goes, each space
        # becomes one hyphen, and Unicode letters stay.
        cases = {
            "Writing Prodigal's FASTA": "writing-prodigals-fasta",
            "`read_paf(filename)`": "read_paffilename",
            "Name-holders": "name-holders",
            "A & B": "a--b",
            "[read_fastx](#fasta-and-fastq) options": "read_fastx-options",
            "Ünïcode Kept": "ünïcode-kept",
            # The site strips the whitespace a removed tag leaves at either end.
            "Trailing <br>": "trailing",
            "<span></span> Leading": "leading",
        }
        for text, slug in cases.items():
            with self.subTest(text=text):
                self.assertEqual(GEN.slugify(text), slug)

    def test_extra_spaces_after_the_hashes_do_not_reach_the_url(self):
        fragment = GEN.parse_fragment(minimal_fragment("###  SAM and BAM"), "writing", "f")
        self.assertEqual(fragment.title, "SAM and BAM")
        self.assertEqual(fragment.url, "/writing/#sam-and-bam")

    def test_closing_hashes_do_not_reach_the_title_or_url(self):
        # Markdown drops a heading's closing hashes before the site slugs it, so the URL .manual prints
        # must too. A hash with no space before it is part of the text.
        cases = {"### Reroot ###": ("Reroot", "/phylogeny/#reroot"), "### C#": ("C#", "/phylogeny/#c")}
        for heading, expected in cases.items():
            with self.subTest(heading=heading):
                fragment = GEN.parse_fragment(minimal_fragment(heading), "phylogeny", "f")
                self.assertEqual((fragment.title, fragment.url), expected)


class HeadingTest(unittest.TestCase):
    """A line inside a code fence is never a heading, or a `# comment` would become a fragment's title
    or a false clash of anchors on a page."""

    def titles(self, text):
        return [heading for _, _, heading in GEN.headings(text)]

    def test_an_indented_fence_holds_its_lines(self):
        # Fences inside list items are indented.
        self.assertEqual(self.titles("- item\n\n  ```bash\n# comment\n  ```\n\n## Real\n"), ["Real"])

    def test_a_longer_fence_holds_a_shorter_one(self):
        # Markdown that shows Markdown opens with four backticks around a three-backtick fence.
        self.assertEqual(self.titles("````markdown\n```sql\n# inside\n```\n````\n\n## Real\n"), ["Real"])

    def test_a_fence_line_with_an_info_string_does_not_close_a_fence(self):
        self.assertEqual(self.titles("```sql\n```python\n# inside\n```\n\n## Real\n"), ["Real"])


class ParseTest(unittest.TestCase):
    def test_markers_are_parsed(self):
        fragment = GEN.parse_fragment(READ_THING, "reading", "read_thing")
        self.assertEqual(fragment.names, ["read_thing", "read_thing_alias"])
        self.assertEqual(fragment.kind, "function")
        self.assertEqual(fragment.also, ["writing"])
        self.assertEqual(fragment.title, "Read a thing")
        self.assertEqual(fragment.summary, "Read things into a table.")
        self.assertEqual(fragment.url, "/reading/#read-a-thing")
        self.assertEqual(fragment.examples, ["SELECT * FROM read_thing('x.thing');"])
        self.assertEqual(
            [(section.kind, section.heading) for section in fragment.sections],
            [
                ("lead", "Read a thing"),
                ("parameters", "Thing parameters"),
                ("notes", "Thing notes"),
            ],
        )

    def test_defaults_are_the_stem_and_function(self):
        fragment = GEN.parse_fragment(minimal_fragment("### Something"), "reading", "do_thing")
        self.assertEqual(fragment.names, ["do_thing"])
        self.assertEqual(fragment.kind, "function")
        self.assertEqual(fragment.also, [])

    def test_copy_fragment_names_its_formats(self):
        fragment = GEN.parse_fragment(COPY_THING, "writing", "copy_thing")
        self.assertEqual(fragment.kind, "copy")
        self.assertEqual(fragment.names, ["thing"])

    def test_requires_lists_the_libraries_in_order(self):
        fragment = GEN.parse_fragment(READ_THING_REQUIRES, "reading", "read_thing")
        self.assertEqual(fragment.requires, ["hmmer", "easel"])

    def test_a_fragment_requires_no_library_by_default(self):
        # Most names are registered in every build, so the reverse coverage check must excuse none of them.
        fragment = GEN.parse_fragment(minimal_fragment("### Something"), "reading", "do_thing")
        self.assertEqual(fragment.requires, [])

    def test_the_lead_holds_the_summary_and_first_example_but_no_section(self):
        # The lead is what a reader gets before asking for a section, so it must not swallow the
        # sections, and no marker may reach a reader.
        lead = GEN.parse_fragment(READ_THING, "reading", "read_thing").sections[0].text
        self.assertIn("Read things into a table.", lead)
        self.assertIn("SELECT * FROM read_thing('x.thing');", lead)
        self.assertNotIn("Thing parameters", lead)
        self.assertNotIn("<!-- manual:", lead)


class CheckTest(TreeTestCase):
    def test_the_valid_tree_passes(self):
        self.write()
        result = self.run_generator("check")
        self.assert_passes(result)
        self.assertNotIn("warning", result.stderr)

    # Layout.

    def test_a_flat_fragment_is_refused_with_where_to_move_it(self):
        self.fragments["stray.md"] = minimal_fragment("### Stray")
        self.write()
        self.assert_fails(self.run_generator("check"), "stray.md", "src/reference/<group>/")

    def test_a_stem_used_in_two_groups_is_refused(self):
        self.fragments["writing/read_thing.md"] = minimal_fragment("### Again")
        self.write()
        self.assert_fails(self.run_generator("check"), "read_thing", "more than one group", "reading", "writing")

    def test_a_fragment_file_name_must_be_snake_case(self):
        # build names a C++ array after the file, so a bad name would otherwise surface as a compile
        # error that names no fragment.
        self.fragments["reading/read-thing2.md"] = BAD_STEM_FRAGMENT
        self.write()
        self.assert_fails(self.run_generator("check"), "read-thing2.md", "file name")

    # The grammar.

    def check_fragment(self, text, *needles, path="reading/read_thing.md"):
        self.fragments[path] = text
        self.write()
        self.assert_fails(self.run_generator("check"), *needles)

    def test_a_fragment_without_a_summary_is_refused(self):
        self.check_fragment(READ_THING.replace("<!-- manual:summary -->\n", ""), "summary")

    def test_a_summary_wrapped_over_two_lines_is_refused(self):
        # .manual shows the summary line alone, so a second line would be cut off without a word.
        self.check_fragment(
            READ_THING.replace("Read things into a table.\n", "Read things\ninto a table.\n"), "summary", "one line"
        )

    def test_an_outline_summary_wrapped_over_two_lines_is_refused(self):
        self.group_pages["reading/_page.md"] = "# Reading data\n\n<!-- manual:summary -->\nRead files\ninto tables.\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "reading/_page.md", "one line")

    def test_a_fragment_with_two_summaries_is_refused(self):
        self.check_fragment(
            READ_THING.replace(
                "Read things into a table.\n",
                "Read things into a table.\n\n<!-- manual:summary -->\nAgain.\n",
            ),
            "summary",
        )

    # The summary limit. A summary is the one line .manual and duckdb_functions() show for a function, so one that
    # runs to a paragraph is no longer a summary; the detail belongs in the section.

    def test_a_summary_over_200_characters_is_refused(self):
        self.check_fragment(READ_THING.replace("Read things into a table.", "x" * 201), "reading/read_thing.md", "200")

    def test_an_outline_summary_over_200_characters_is_refused(self):
        self.group_pages["reading/_page.md"] = READING_PAGE.replace("Read files into tables.", "x" * 201)
        self.write()
        self.assert_fails(self.run_generator("check"), "reading/_page.md", "200")

    def test_a_summary_of_200_characters_passes(self):
        # Counted in characters, as a reader sees them: the é is two bytes in UTF-8, so this summary is 201 bytes.
        summary = "é" + "x" * 199
        self.fragments["reading/read_thing.md"] = READ_THING.replace("Read things into a table.", summary)
        self.group_pages["reading/_page.md"] = READING_PAGE.replace("Read files into tables.", summary)
        self.write()
        self.assert_passes(self.run_generator("check"))

    def test_manual_description_is_an_unknown_marker(self):
        self.check_fragment(READ_THING.replace("manual:summary", "manual:description"), "manual:description")

    def test_manual_url_is_an_unknown_marker(self):
        self.check_fragment(
            READ_THING.replace(
                "### Read a thing\n",
                "### Read a thing\n\n<!-- manual:url /reading/#read-a-thing -->\n",
            ),
            "manual:url",
        )

    def test_a_function_without_an_example_is_refused(self):
        self.check_fragment(READ_THING.replace("<!-- manual:example -->\n", ""), "example")

    def test_an_example_marker_must_precede_a_sql_fence(self):
        # The fragment keeps a valid first example, so only the stray marker can fail it: that example
        # would otherwise be dropped from .manual without a word.
        self.check_fragment(
            READ_THING + "\n<!-- manual:example -->\nText.\n```sql\nSELECT 2;\n```\n",
            "must be followed by a ```sql fence",
        )

    def test_a_marker_that_misses_the_exact_form_is_refused(self):
        # A near-miss is neither parsed nor removed from the page, so its example or section would vanish
        # without a word.
        for near_miss in (
            "<!--manual:example-->",
            "  <!-- manual:example -->",
            "<!--  manual:example -->",
            "<!-- Manual:example -->",
            "<!--- manual:example -->",
            "<!-- manual :example -->",
            "<!-- manual-example -->",
        ):
            with self.subTest(marker=near_miss):
                self.check_fragment(READ_THING.replace("<!-- manual:example -->", near_miss), "malformed marker")

    def test_a_copy_fragment_must_name_its_formats(self):
        self.check_fragment(
            COPY_THING.replace("<!-- manual:names thing -->\n", ""),
            "manual:names",
            path="writing/copy_thing.md",
        )

    def test_an_unknown_kind_is_refused(self):
        self.check_fragment(
            COPY_THING.replace("manual:kind copy", "manual:kind table"),
            "table",
            path="writing/copy_thing.md",
        )

    def test_a_section_marker_must_precede_a_heading(self):
        self.check_fragment(
            READ_THING.replace("<!-- manual:notes -->\n#### Thing notes", "<!-- manual:notes -->\nThing notes"),
            "heading",
        )

    def test_parameters_may_not_repeat(self):
        self.check_fragment(
            READ_THING + "\n<!-- manual:parameters -->\n#### More parameters\n\nMore.\n",
            "parameters",
        )

    def test_descriptor_markers_come_before_the_first_heading(self):
        self.check_fragment(
            READ_THING.replace("<!-- manual:also writing -->\n", "").replace(
                "### Read a thing\n", "### Read a thing\n<!-- manual:also writing -->\n"
            ),
            "before the first heading",
        )

    def test_a_fragment_without_a_heading_is_refused(self):
        self.check_fragment(
            "<!-- manual:summary -->\nNo title.\n\n<!-- manual:example -->\n```sql\nSELECT 1;\n```\n",
            "has no heading",
        )

    # Names.

    def test_a_private_name_is_refused(self):
        self.check_fragment(
            READ_THING.replace("manual:names read_thing", "manual:names _hidden read_thing"),
            "_hidden",
        )

    def test_a_name_that_is_not_lowercase_snake_case_is_refused(self):
        self.check_fragment(
            READ_THING.replace("manual:names read_thing", "manual:names Read_Thing"),
            "Read_Thing",
        )

    def test_a_name_documented_twice_is_refused(self):
        self.fragments["writing/copy_thing.md"] = COPY_THING.replace("manual:names thing", "manual:names read_thing")
        self.write()
        self.assert_fails(self.run_generator("check"), "read_thing", "read_thing.md", "copy_thing.md")

    def test_a_concept_needs_no_example(self):
        self.fragments["reading/about_things.md"] = CONCEPT_THING
        self.placements["reading"].append("about_things")
        self.write()
        self.assert_passes(self.run_generator("check"))

    def test_a_name_may_not_be_a_group_name(self):
        self.check_fragment(
            COPY_THING.replace("manual:names thing", "manual:names writing"),
            "writing",
            "group",
            path="writing/copy_thing.md",
        )

    # Also.

    def test_also_must_name_a_group(self):
        self.check_fragment(READ_THING.replace("manual:also writing", "manual:also"), "manual:also names no group")

    def test_every_command_refuses_an_also_naming_an_unknown_or_its_own_group(self):
        # build reads the groups from the folders under src/reference/; check and docs read them from
        # the table of contents.
        output = str(self.root / "build" / "miint_reference_data.hpp")
        for group in ("nowhere", "reading"):
            self.fragments["reading/read_thing.md"] = READ_THING.replace("manual:also writing", f"manual:also {group}")
            self.write()
            for command in (["check"], ["build", "--output", output], ["docs"]):
                with self.subTest(group=group, command=command[0]):
                    self.assert_fails(self.run_generator(*command), "manual:also", group)

    def test_also_must_name_an_existing_group(self):
        self.check_fragment(READ_THING.replace("manual:also writing", "manual:also nowhere"), "nowhere")

    def test_also_may_not_name_the_fragments_own_group(self):
        self.check_fragment(READ_THING.replace("manual:also writing", "manual:also reading"), "also", "reading")

    # Requires.

    def test_a_fragment_may_require_libraries(self):
        self.fragments["reading/read_thing.md"] = READ_THING_REQUIRES
        self.write()
        self.assert_passes(self.run_generator("check"))

    def test_requires_must_name_a_library(self):
        # An empty list would mark the names optional while excusing them in no build.
        self.check_fragment(
            READ_THING_REQUIRES.replace("manual:requires hmmer easel", "manual:requires"),
            "manual:requires names no library",
        )

    def test_requires_may_not_repeat(self):
        # One line lists every library, as manual:names lists every name.
        self.check_fragment(
            READ_THING_REQUIRES.replace(
                "<!-- manual:requires hmmer easel -->\n",
                "<!-- manual:requires hmmer -->\n<!-- manual:requires easel -->\n",
            ),
            "manual:requires appears more than once",
        )

    def test_requires_may_not_repeat_a_library(self):
        # As manual:names refuses a repeated name.
        self.check_fragment(
            READ_THING_REQUIRES.replace("manual:requires hmmer easel", "manual:requires hmmer hmmer"),
            "manual:requires repeats a library",
        )

    def test_a_concept_may_not_require_a_library(self):
        # A concept documents no function or format, so no build registers or lacks one: the marker would do nothing.
        self.fragments["reading/about_things.md"] = "<!-- manual:requires hmmer -->\n" + CONCEPT_THING
        self.placements["reading"].append("about_things")
        self.write()
        self.assert_fails(self.run_generator("check"), "about_things.md", "manual:requires", "concept")

    def test_requires_comes_before_the_first_heading(self):
        self.check_fragment(
            READ_THING_REQUIRES.replace("<!-- manual:requires hmmer easel -->\n", "").replace(
                "### Read a thing\n", "### Read a thing\n<!-- manual:requires hmmer easel -->\n"
            ),
            "manual:requires must come before the first heading",
        )

    # Groups and _page.md.

    def test_every_group_needs_a_page_outline(self):
        del self.group_pages["reading/_page.md"]
        self.write()
        self.assert_fails(self.run_generator("check"), "reading/_page.md")

    def test_the_outline_title_matches_the_docs_page(self):
        self.group_pages["reading/_page.md"] = READING_PAGE.replace("# Reading data", "# Reading stuff")
        self.write()
        self.assert_fails(self.run_generator("check"), "Reading stuff", "Reading data")

    def test_the_outline_needs_one_summary(self):
        self.group_pages["reading/_page.md"] = "# Reading data\n\nRead files into tables.\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "reading/_page.md", "summary")

    def test_a_folder_that_is_not_a_group_is_refused(self):
        self.group_pages["nogroup/_page.md"] = "# Nothing\n\n<!-- manual:summary -->\nNone.\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "nogroup")

    # Placement and freshness.

    def test_an_unplaced_fragment_is_refused(self):
        self.placements["reading"] = []
        self.write()
        self.assert_fails(self.run_generator("check"), "read_thing", "reference section")

    def test_a_fragment_placed_outside_its_group_page_is_refused(self):
        self.placements["reading"] = []
        self.placements["writing"] = ["copy_thing", "read_thing"]
        self.write()
        self.assert_fails(self.run_generator("check"), "read_thing", "docs/writing.md")

    def test_a_page_marker_without_a_fragment_is_refused(self):
        self.placements["reading"] = ["read_thing", "ghost"]
        self.write()
        self.assert_fails(self.run_generator("check"), "ghost")

    def test_a_stale_page_is_refused_and_says_how_to_regenerate(self):
        self.write()
        page = self.root / "docs" / "reading.md"
        page.write_text(
            page.read_text(encoding="utf-8").replace("Notes about things.", "Old notes."),
            encoding="utf-8",
        )
        self.assert_fails(self.run_generator("check"), "docs/reading.md", "generate-reference.py docs")

    # Unique slugs on a page that holds fragments.

    def test_a_heading_that_repeats_a_fragment_title_is_refused(self):
        self.page_extra["reading"] = "\n## Read a thing\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "read-a-thing", "docs/reading.md")

    def test_any_two_headings_with_one_slug_are_refused(self):
        self.page_extra["reading"] = "\n## Other\n\nText.\n\n## Other\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "other", "docs/reading.md")

    def test_a_heading_inside_a_code_fence_is_not_a_heading(self):
        self.page_extra["reading"] = "\n```text\n### Read a thing\n```\n"
        self.write()
        self.assert_passes(self.run_generator("check"))

    # The gap list.

    def test_the_gap_list_must_exist(self):
        self.gaps = None
        self.write()
        self.assert_fails(self.run_generator("check"), "_undocumented.txt")

    def test_the_gap_list_must_be_sorted(self):
        self.gaps = "zeta_fn\nother_fn\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "_undocumented.txt", "sorted")

    def test_the_gap_list_may_not_repeat_a_name(self):
        self.gaps = "other_fn\nother_fn\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "_undocumented.txt", "other_fn")

    def test_the_gap_list_may_not_hold_a_documented_name(self):
        # So the list can only shrink: documenting a name means taking it off the list.
        self.gaps = "other_fn\nread_thing_alias\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "read_thing_alias", "documented")

    def test_the_gap_list_may_not_hold_a_private_name(self):
        self.gaps = "_private\nother_fn\n"
        self.write()
        self.assert_fails(self.run_generator("check"), "_private")

    # The size warning: 8,000 bytes, a warning that never fails.

    def notes_of_size(self, size):
        # The notes section is the fragment's last: its heading line, a blank line, the filler
        # and its newline. Markers do not count; a reader never sees them.
        heading = "#### Thing notes\n\n"
        filler = "x" * (size - len(heading) - 1)
        return READ_THING.replace("Notes about things.", filler)

    def test_a_section_of_8000_bytes_passes_quietly(self):
        self.fragments["reading/read_thing.md"] = self.notes_of_size(8000)
        self.write()
        result = self.run_generator("check")
        self.assert_passes(result)
        self.assertNotIn("warning", result.stderr)

    def test_a_section_of_8001_bytes_warns_but_passes(self):
        self.fragments["reading/read_thing.md"] = self.notes_of_size(8001)
        self.write()
        result = self.run_generator("check")
        self.assert_passes(result)
        self.assertIn("warning", result.stderr)
        self.assertIn("Thing notes", result.stderr)
        self.assertIn("8001", result.stderr)


class BuildTest(TreeTestCase):
    def build(self):
        output = self.root / "build" / "miint_reference_data.hpp"
        result = self.run_generator("build", "--output", str(output))
        return result, output

    def test_build_reads_only_the_fragments(self):
        # CMake runs `build` at configure time; it reads only src/reference/, so building does not
        # depend on the pages under docs/.
        self.write()
        for page in (self.root / "docs").iterdir():
            page.unlink()
        (self.root / "docs").rmdir()
        result, output = self.build()
        self.assert_passes(result)
        self.assertTrue(output.exists())

    def test_build_holds_every_documented_function_name(self):
        self.write()
        result, output = self.build()
        self.assert_passes(result)
        text = output.read_text(encoding="utf-8")
        description = "Read things into a table. Full documentation: " + ROOT_URL + "/reading/#read-a-thing"
        for literal in [
            "read_thing",
            "read_thing_alias",
            "reading",
            description,
            "SELECT * FROM read_thing('x.thing');",
        ]:
            with self.subTest(literal=literal):
                self.assertIn(json.dumps(literal, ensure_ascii=False), text)

    def test_build_lists_copy_formats_without_a_description(self):
        # COPY formats have no FunctionDescription to fill; the coverage test needs their names.
        self.write()
        result, output = self.build()
        self.assert_passes(result)
        text = output.read_text(encoding="utf-8")
        self.assertIn(json.dumps("thing"), text)
        self.assertNotIn("Write query results to THING files.", text)

    def requirement(self, name, library):
        # The header's (name, library) entry, one for each library a documented name requires.
        return f"{{{json.dumps(name)}, {json.dumps(library)}}}"

    def test_build_holds_the_libraries_each_documented_name_requires(self):
        # The reverse coverage check excuses a documented name the build lacks only when one of these libraries is
        # absent from miint_versions(), so each of the fragment's names carries all of them, and a name from a
        # fragment without manual:requires carries none.
        self.fragments["reading/read_thing.md"] = READ_THING_REQUIRES
        self.write()
        result, output = self.build()
        self.assert_passes(result)
        text = output.read_text(encoding="utf-8")
        for name in ("read_thing", "read_thing_alias"):
            for library in ("hmmer", "easel"):
                with self.subTest(name=name, library=library):
                    self.assertIn(self.requirement(name, library), text)
        self.assertIsNone(re.search(r'\{"thing", "[^"]*"\}', text))

    def test_build_holds_the_libraries_a_copy_format_requires(self):
        # A COPY format can be optional too: biom is written only by builds with HDF5.
        self.fragments["writing/copy_thing.md"] = COPY_THING.replace(
            "<!-- manual:names thing -->\n", "<!-- manual:names thing -->\n<!-- manual:requires HDF5 -->\n"
        )
        self.write()
        result, output = self.build()
        self.assert_passes(result)
        self.assertIn(self.requirement("thing", "HDF5"), output.read_text(encoding="utf-8"))

    def test_build_holds_the_gap_list(self):
        self.write()
        result, output = self.build()
        self.assert_passes(result)
        text = output.read_text(encoding="utf-8")
        self.assertIn(json.dumps("other_fn"), text)
        self.assertIn(json.dumps("zeta_fn"), text)

    def test_build_rewrites_nothing_when_nothing_changed(self):
        # Rewriting an unchanged header would recompile its includers on every configure.
        self.write()
        result, output = self.build()
        self.assert_passes(result)
        os.utime(output, ns=(1_000_000_000_000_000_000, 1_000_000_000_000_000_000))
        result, output = self.build()
        self.assert_passes(result)
        self.assertEqual(output.stat().st_mtime_ns, 1_000_000_000_000_000_000)

    def test_build_refuses_a_broken_fragment(self):
        self.fragments["reading/read_thing.md"] = READ_THING.replace("<!-- manual:summary -->\n", "")
        self.write()
        result, _ = self.build()
        self.assert_fails(result, "summary")

    def test_build_refuses_a_fragment_file_name_that_is_not_snake_case(self):
        # Configure runs build alone, so build must refuse what check refuses about the C++ it writes.
        self.fragments["reading/read-thing2.md"] = BAD_STEM_FRAGMENT
        self.write()
        result, _ = self.build()
        self.assert_fails(result, "read-thing2.md", "file name")

    def test_build_refuses_a_name_documented_twice(self):
        self.fragments["writing/copy_thing.md"] = COPY_THING.replace("manual:names thing", "manual:names read_thing")
        self.write()
        result, _ = self.build()
        self.assert_fails(result, "read_thing", "documented by both")

    def test_build_refuses_a_stem_used_in_two_groups(self):
        # Fragments are kept by stem, so one of the two would be dropped from the header without a word.
        self.fragments["writing/read_thing.md"] = minimal_fragment("### Again")
        self.write()
        result, _ = self.build()
        self.assert_fails(result, "read_thing", "more than one group")

    def test_build_compiles_no_entry_for_a_concept(self):
        # A concept documents no function or COPY format, so DuckDB has no entry to describe with it.
        self.fragments["reading/about_things.md"] = CONCEPT_THING
        self.placements["reading"].append("about_things")
        self.write()
        result, output = self.build()
        self.assert_passes(result)
        text = output.read_text(encoding="utf-8")
        self.assertNotIn("about_things", text)
        self.assertNotIn("How things are organized.", text)


class DocsTest(TreeTestCase):
    def test_docs_fills_each_section_with_the_fragment_minus_its_markers(self):
        self.write(empty_sections=True)
        self.assert_passes(self.run_generator("docs"))
        for group in self.titles:
            with self.subTest(group=group):
                page = (self.root / "docs" / f"{group}.md").read_text(encoding="utf-8")
                self.assertEqual(page, self.render_page(group))
                self.assertNotIn("<!-- manual:", page)

    def test_docs_leaves_current_pages_untouched(self):
        self.write()
        page = self.root / "docs" / "reading.md"
        os.utime(page, ns=(1_000_000_000_000_000_000, 1_000_000_000_000_000_000))
        self.assert_passes(self.run_generator("docs"))
        self.assertEqual(page.stat().st_mtime_ns, 1_000_000_000_000_000_000)


class RepositoryTest(unittest.TestCase):
    def test_the_repository_passes_check(self):
        result = subprocess.run([sys.executable, str(SCRIPT), "check"], capture_output=True, text=True, cwd=REPO)
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
