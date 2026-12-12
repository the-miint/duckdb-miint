"""Generate the function reference from the fragments under src/reference/.

A fragment, src/reference/<group>/<stem>.md, documents public functions, a COPY format or a
concept. <group> is a topic page listed under an H2 of docs/table_of_contents.md, and
src/reference/<group>/_page.md holds that page's title and one-line summary. Markers in HTML
comments describe a fragment:

    <!-- manual:names a b -->     the names documented (default: the stem; required for copy)
    <!-- manual:also <group> -->  other groups the fragment belongs to
    <!-- manual:kind copy -->     function (the default), copy or concept
    <!-- manual:requires a b -->  the libraries the names need, as miint_versions() names them; a
                                  build without one of them does not register the names
    <!-- manual:summary -->       the line after it is the one-line summary
    <!-- manual:example -->       the line after it opens a ```sql fence, an example
    <!-- manual:parameters -->    the line after it is a heading, which starts a section; also
                                  columns, examples, notes and related

The names, also, kind and requires markers come before the fragment's first heading, its title;
the section URL is the group's page and the title's slug. src/reference/_undocumented.txt lists
the public names not yet documented. See docs/internals/architecture.md, "Documenting a new
public function".
"""

import argparse
import json
import re
import sys
import unicodedata
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

DOCUMENTATION_ROOT = "https://the-miint.github.io/duckdb-miint"
# Bytes. DuckDB's agent mode shows a result of up to 10,000 bytes whole, and one row per line adds
# about 11%, so a section under this limit reaches an agent whole.
SECTION_LIMIT = 8000
GAP_LIST = "_undocumented.txt"
PAGE_OUTLINE = "_page.md"
# Characters. A summary is the one line .manual and duckdb_functions() show for a function, or the line that
# introduces a group; the detail belongs in the section.
SUMMARY_LIMIT = 200

KINDS = ("function", "copy", "concept")
DESCRIPTORS = ("names", "also", "kind", "requires")
SECTION_KINDS = ("parameters", "columns", "examples", "notes", "related")
REPEATABLE_SECTIONS = ("examples", "notes")

NAME = re.compile(r"[a-z][a-z0-9_]*")
MARKER = re.compile(r"<!-- manual:([a-z]+)(?: (.*?))? -->")
MARKER_LINE = re.compile(r"^<!-- manual:.* -->\n", re.MULTILINE)
# Anything that looks like a marker, so a near-miss is reported instead of passed over.
MARKER_LIKE = re.compile(r"[ \t]*<!--+[ \t]*manual\b", re.IGNORECASE)
# An ATX heading; a closing run of hashes after a space is not part of its text.
HEADING = re.compile(r"(#{1,6})[ \t]+(.*?)(?:[ \t]+#+)?[ \t]*")
# A fence line, at any indentation (fences in list items are indented): its run of backticks or
# tildes, and what follows the run.
FENCE = re.compile(r"[ \t]*(`{3,}|~{3,})(.*)")
EXAMPLE = re.compile(
    r"^<!-- manual:example -->\n```sql[ \t]*\n((?:(?!^```)[^\n]*\n)+)^```+[ \t]*$",
    re.MULTILINE,
)
REFERENCE_SECTION = re.compile(
    r"^(<!-- BEGIN REFERENCE: ([a-z_][a-z0-9_]*) -->\n).*?(^<!-- END REFERENCE: \2 -->$)",
    re.MULTILINE | re.DOTALL,
)
REFERENCE_MARKER = re.compile(r"^<!-- (?:BEGIN|END) REFERENCE:", re.MULTILINE)
TOC_LINK = re.compile(r"\]\(([a-z0-9_]+)\.md(?:#[^)]*)?\)")
LINK = re.compile(r"\[([^\]]*)\]\([^)]*\)")
TAG = re.compile(r"</?[^>]*>")
NOT_SLUG = re.compile(r"[^\w\- ]")

NO_SUMMARY_LINE = "manual:summary must be followed by its one-line summary"
WRAPPED_SUMMARY = "the summary after manual:summary must be one line, with a blank line after it"
ONE_SUMMARY = "needs exactly one manual:summary line"


class FragmentError(ValueError):
    def __init__(self, problems):
        super().__init__("; ".join(problems))
        self.problems = problems


@dataclass
class Section:
    kind: str
    heading: str
    text: str

    @property
    def size(self):
        """Bytes, as a reader receives them."""
        return len(self.text.encode("utf-8"))


@dataclass
class Fragment:
    group: str
    stem: str
    names: list
    kind: str
    also: list
    requires: list
    title: str
    summary: str
    url: str
    examples: list
    sections: list
    text: str

    @property
    def path(self):
        return f"src/reference/{self.group}/{self.stem}.md"


def slugify(text):
    """The id the site gives a heading: pymdownx.slugs.slugify with case "lower", as the
    the-miint.github.io mkdocs.yml configures it, applied to the heading's rendered text.

    Links, code spans and HTML tags are reduced to their text. Other inline markup, such as
    _emphasis_, is not rendered here and would slug differently on the site.
    """
    text = TAG.sub("", LINK.sub(r"\1", text).replace("`", "")).strip()
    text = unicodedata.normalize("NFC", text).lower()
    return NOT_SLUG.sub("", text).replace(" ", "-")


def closes(fence, line):
    """Whether `line` closes the fence opened by `fence`: a run of the same character at least as long,
    with nothing after it."""
    match = FENCE.fullmatch(line)
    return bool(match) and match[1][0] == fence[0] and len(match[1]) >= len(fence) and not match[2].strip()


def headings(text):
    """Yield (line index, level, text) for each ATX heading outside code fences."""
    fence = None
    for index, line in enumerate(text.split("\n")):
        if fence is not None:
            if closes(fence, line):
                fence = None
            continue
        opening = FENCE.fullmatch(line)
        if opening:
            fence = opening[1]
            continue
        match = HEADING.fullmatch(line)
        if match:
            yield index, len(match[1]), match[2]


def invalid_name(name):
    return f"invalid name {name!r}: names are lowercase snake_case and never start with _"


def is_text(line):
    return bool(line.strip()) and not line.startswith(("#", "<!--", "```", "~~~"))


def marker_lines(lines):
    """Yield (index, line, match) for each line that starts a manual: marker; match is None when
    the marker is malformed."""
    for index, line in enumerate(lines):
        if MARKER_LIKE.match(line):
            yield index, line, MARKER.fullmatch(line)


def summary_problem(lines, index):
    """What is wrong with the summary after the manual:summary marker at index, or None.

    The summary is the next line, alone: .manual shows that line, so a paragraph that runs on
    would be cut off.
    """
    following = lines[index + 1 : index + 3] + ["", ""]
    if not is_text(following[0]):
        return NO_SUMMARY_LINE
    if is_text(following[1]):
        return WRAPPED_SUMMARY
    length = len(following[0].strip())
    if length > SUMMARY_LIMIT:
        return (
            f"the summary is {length} characters, over {SUMMARY_LIMIT}; keep it to one short line and move the "
            f"detail into the section"
        )
    return None


def split_sections(lines, title, starts):
    """Cut a fragment into its lead and one section per section marker, markers removed.

    starts holds (line index, section kind, heading) for each section marker, in order.
    """
    bounds = [0] + [index for index, _, _ in starts] + [len(lines)]
    labels = [("lead", title)] + [(kind, heading) for _, kind, heading in starts]
    sections = []
    for (kind, heading), start, end in zip(labels, bounds, bounds[1:]):
        chunk = "\n".join(lines[start:end]) + ("\n" if end < len(lines) else "")
        sections.append(Section(kind, heading, MARKER_LINE.sub("", chunk)))
    return sections


def parse_fragment(text, group, stem):
    """Parse one fragment, raising FragmentError with every problem found."""
    problems = []
    lines = text.split("\n")
    titles = {index: heading for index, _, heading in headings(text)}
    first_heading = min(titles, default=None)
    names = requires = None
    kinds, also, summaries, starts = [], [], [], []
    example_markers = 0

    for index, line, match in marker_lines(lines):
        if not match:
            problems.append(f"line {index + 1}: malformed marker {line!r}")
            continue
        marker, value = match[1], (match[2] or "").strip()
        before_title = first_heading is None or index < first_heading
        if marker in DESCRIPTORS:
            if not before_title:
                problems.append(f"manual:{marker} must come before the first heading")
            if marker == "names":
                if names is not None:
                    problems.append("manual:names appears more than once")
                names = value.split()
            elif marker == "kind":
                kinds.append(value)
            elif marker == "requires":
                if requires is not None:
                    problems.append("manual:requires appears more than once")
                if not value:
                    problems.append("manual:requires names no library")
                requires = value.split()
            elif not value:
                problems.append("manual:also names no group")
            else:
                also.extend(value.split())
        elif marker not in ("summary", "example") + SECTION_KINDS:
            problems.append(f"unknown marker manual:{marker}")
        elif value:
            problems.append(f"manual:{marker} takes no value")
        elif before_title:
            problems.append(f"manual:{marker} must come after the first heading")
        elif marker == "summary":
            problem = summary_problem(lines, index)
            if problem:
                problems.append(problem)
            else:
                summaries.append(lines[index + 1].strip())
        elif marker == "example":
            example_markers += 1
        elif index + 1 in titles:
            starts.append((index, marker, titles[index + 1]))
        else:
            problems.append(f"manual:{marker} must be followed by a heading")

    kind = kinds[0] if kinds else "function"
    if len(kinds) > 1:
        problems.append("manual:kind appears more than once")
    if kind not in KINDS:
        problems.append(f"unknown kind {kind!r}: use one of {', '.join(KINDS)}")
    if names is None:
        if kind == "copy":
            problems.append("a copy fragment must declare its formats with manual:names")
        names = [stem]
    if not names:
        problems.append("manual:names lists no name")
    problems.extend(invalid_name(name) for name in names if not NAME.fullmatch(name))
    if len(set(names)) != len(names):
        problems.append("manual:names repeats a name")
    if requires and len(set(requires)) != len(requires):
        problems.append("manual:requires repeats a library")
    if requires is not None and kind == "concept":
        problems.append("manual:requires on a concept, which documents no function or format for a build to lack")

    if first_heading is None:
        problems.append("has no heading: the first heading is the fragment's title")
    if len(summaries) != 1:
        problems.append(ONE_SUMMARY)
    examples = [example.removesuffix("\n") for example in EXAMPLE.findall(text)]
    if len(examples) != example_markers:
        problems.append("every manual:example must be followed by a ```sql fence")
    if kind != "concept" and not examples:
        problems.append("needs at least one manual:example before a ```sql fence")
    found = Counter(marker for _, marker, _ in starts)
    problems.extend(
        f"manual:{section} appears more than once"
        for section in SECTION_KINDS
        if section not in REPEATABLE_SECTIONS and found[section] > 1
    )
    if problems:
        raise FragmentError(problems)

    title = titles[first_heading]
    return Fragment(
        group=group,
        stem=stem,
        names=names,
        kind=kind,
        also=also,
        requires=requires or [],
        title=title,
        summary=summaries[0],
        url=f"/{group}/#{slugify(title)}",
        examples=examples,
        sections=split_sections(lines, title, starts),
        text=text,
    )


def parse_outline(text):
    """Return (title, problems) for a group's _page.md: its H1 and exactly one summary."""
    lines = text.split("\n")
    title = lines[0][2:].strip() if lines[0].startswith("# ") else None
    problems = [] if title else ["its first line must be the page title, '# <title>'"]
    summaries = 0
    for index, _, match in marker_lines(lines):
        if not match or match[1] != "summary" or match[2]:
            problems.append(f"line {index + 1}: only <!-- manual:summary --> belongs here")
            continue
        problem = summary_problem(lines, index)
        if problem:
            problems.append(problem)
        else:
            summaries += 1
    if summaries != 1:
        problems.append(ONE_SUMMARY)
    return title, problems


class Repository:
    """Everything under src/reference/, read once, with the problems found while reading it."""

    def __init__(self, root):
        self.root = root
        self.source = root / "src" / "reference"
        self.fragments = {}
        self.broken = set()
        self.outlines = {}
        self.folders = set()
        self.gaps = None
        self.problems = []
        located = {}
        for path in sorted(self.source.rglob("*")):
            relative = path.relative_to(self.source)
            if any(part.startswith(".") for part in relative.parts):
                continue
            if path.is_dir():
                if len(relative.parts) == 1:
                    self.folders.add(path.name)
                continue
            shown = path.relative_to(root).as_posix()
            if relative.as_posix() == GAP_LIST:
                self.gaps = path.read_text(encoding="utf-8").splitlines()
            elif len(relative.parts) == 1 and path.suffix == ".md":
                self.problems.append(
                    f"{shown}: fragments live in group folders; move it to "
                    f"src/reference/<group>/{path.name}"
                )
            elif len(relative.parts) == 2 and path.name == PAGE_OUTLINE:
                self.outlines[relative.parts[0]] = path
            elif len(relative.parts) == 2 and path.suffix == ".md":
                group, stem = relative.parts[0], path.stem
                if not NAME.fullmatch(stem):
                    self.problems.append(
                        f"{shown}: the file name must be lowercase snake_case: build names C++ data after it"
                    )
                located.setdefault(stem, []).append(group)
                try:
                    text = path.read_text(encoding="utf-8")
                    self.fragments[stem] = parse_fragment(text, group, stem)
                except FragmentError as error:
                    self.broken.add(stem)
                    self.problems.extend(f"{shown}: {problem}" for problem in error.problems)
            else:
                self.problems.append(
                    f"{shown}: unexpected file; src/reference/ holds group folders of "
                    f"fragments and {GAP_LIST}"
                )
        for stem, groups in sorted(located.items()):
            if len(groups) > 1:
                self.problems.append(
                    f"fragment name {stem} is used in more than one group: {', '.join(groups)}"
                )

    def documented(self):
        """Map each documented name to the fragment that documents it, reporting repeats."""
        owners = {}
        for fragment in self.fragments.values():
            for name in fragment.names:
                if name in owners:
                    self.problems.append(
                        f"name {name} is documented by both {owners[name].path} and "
                        f"{fragment.path}"
                    )
                else:
                    owners[name] = fragment
        return owners

    def check_names(self, groups):
        owners = self.documented()
        for name, fragment in sorted(owners.items()):
            if name in groups:
                self.problems.append(
                    f"{fragment.path}: name {name} is also a group name; names and groups differ"
                )
        for fragment in self.fragments.values():
            for other in fragment.also:
                if other == fragment.group:
                    self.problems.append(
                        f"{fragment.path}: manual:also names the fragment's own group {other}"
                    )
                elif other not in groups:
                    self.problems.append(
                        f"{fragment.path}: manual:also names unknown group {other}"
                    )
        return owners

    def check_gaps(self, owners):
        shown = f"src/reference/{GAP_LIST}"
        if self.gaps is None:
            self.problems.append(
                f"{shown} is missing: it lists the public names not yet documented, one per line"
            )
            return
        for name in self.gaps:
            if not NAME.fullmatch(name):
                self.problems.append(f"{shown}: {invalid_name(name)}")
            elif name in owners:
                self.problems.append(f"{shown}: {name} is documented; remove it from the list")
        for name in sorted(name for name, count in Counter(self.gaps).items() if count > 1):
            self.problems.append(f"{shown}: {name} appears more than once")
        if self.gaps != sorted(self.gaps):
            self.problems.append(f"{shown} must be sorted")

    def groups(self):
        """The page stems linked under the H2 headings of docs/table_of_contents.md."""
        contents = self.root / "docs" / "table_of_contents.md"
        if not contents.exists():
            self.problems.append("docs/table_of_contents.md is missing: it defines the groups")
            return set()
        groups, listed = set(), False
        for line in contents.read_text(encoding="utf-8").split("\n"):
            if line.startswith("# "):
                listed = False
            elif line.startswith("## "):
                listed = True
            if listed:
                groups.update(TOC_LINK.findall(line))
        return groups

    def check_outlines(self, groups):
        for folder in sorted(self.folders - groups):
            self.problems.append(
                f"src/reference/{folder}/: {folder} is not a group; groups are the pages listed "
                f"under the H2 headings of docs/table_of_contents.md"
            )
        for group in sorted(groups):
            shown = f"src/reference/{group}/{PAGE_OUTLINE}"
            if group not in self.outlines:
                self.problems.append(
                    f"{shown} is missing: every group has a title and a one-line summary"
                )
                continue
            title, problems = parse_outline(self.outlines[group].read_text(encoding="utf-8"))
            self.problems.extend(f"{shown}: {problem}" for problem in problems)
            page = self.root / "docs" / f"{group}.md"
            page_title = page_h1(page)
            if title and page_title != title:
                self.problems.append(
                    f"{shown}: title {title!r} does not match docs/{group}.md's {page_title!r}"
                )

    def render_pages(self):
        """Return {page: text} for every docs/ page holding a reference section, filled in."""
        outputs, placed = {}, {}
        for page in sorted((self.root / "docs").rglob("*.md")):
            shown = page.relative_to(self.root).as_posix()
            original = page.read_text(encoding="utf-8")

            def fill(match, shown=shown):
                stem = match[2]
                if stem in placed or (stem not in self.fragments and stem not in self.broken):
                    self.problems.append(f"{shown}: unknown or duplicate reference section {stem}")
                    return match[0]
                placed[stem] = shown
                if stem in self.broken:
                    return match[0]
                fragment = self.fragments[stem]
                if shown != f"docs/{fragment.group}.md":
                    self.problems.append(
                        f"{shown}: reference section {stem} belongs to group {fragment.group}; "
                        f"place it on docs/{fragment.group}.md"
                    )
                return match[1] + MARKER_LINE.sub("", fragment.text) + match[3]

            updated, count = REFERENCE_SECTION.subn(fill, original)
            if len(REFERENCE_MARKER.findall(original)) != 2 * count:
                self.problems.append(f"{shown}: mismatched reference section markers")
            if count:
                outputs[page] = updated
        missing = sorted(set(self.fragments) - set(placed))
        if missing:
            self.problems.append(
                f"missing reference section markers for: {', '.join(missing)}; place each "
                f"fragment on docs/<group>.md between <!-- BEGIN REFERENCE: <stem> --> and "
                f"<!-- END REFERENCE: <stem> -->"
            )
        return outputs

    def check_pages(self, outputs):
        for page, text in outputs.items():
            shown = page.relative_to(self.root).as_posix()
            if page.read_text(encoding="utf-8") != text:
                self.problems.append(f"{shown} is stale: run scripts/generate-reference.py docs")
            seen = {}
            for index, _, heading in headings(text):
                slug = slugify(heading)
                if slug in seen:
                    self.problems.append(
                        f"{shown}: the headings on lines {seen[slug]} and {index + 1} share the "
                        f"slug {slug}; the site would give the second another id"
                    )
                else:
                    seen[slug] = index + 1

    def warnings(self):
        return [
            f"{fragment.path}: section '{section.heading}' is {section.size} bytes, over "
            f"{SECTION_LIMIT}; split it, so DuckDB's agent mode shows each part whole"
            for fragment in self.fragments.values()
            for section in fragment.sections
            if section.size > SECTION_LIMIT
        ]


def page_h1(page):
    if not page.exists():
        return None
    text = page.read_text(encoding="utf-8")
    return next((heading for _, level, heading in headings(text) if level == 1), None)


def literal(text):
    return json.dumps(text, ensure_ascii=False)


def constexpr_array(element, name, items):
    """A std::array declaration; items are C++ initializers, one per line."""
    if not items:
        return [f"inline constexpr std::array<{element}, 0> {name} = {{}};"]
    return (
        [f"inline constexpr std::array<{element}, {len(items)}> {name} = {{{{"]
        + [f"\t{item}," for item in items]
        + ["}};"]
    )


def render_header(fragments, gaps):
    """The C++ data the extension compiles: function descriptions, COPY formats, the libraries each name
    requires, the gap list."""
    documented = sorted(
        (name, fragment)
        for fragment in fragments.values()
        if fragment.kind == "function"
        for name in fragment.names
    )
    copies = sorted(
        name for fragment in fragments.values() if fragment.kind == "copy" for name in fragment.names
    )
    lines = [
        "// Generated by scripts/generate-reference.py from src/reference/. Do not edit.",
        "#pragma once",
        "",
        "#include <array>",
        "#include <cstddef>",
        "",
        "namespace miint::reference::data {",
        "",
        "struct Function {",
        "\tconst char *name;",
        "\tconst char *group;",
        "\tconst char *description;",
        "\tconst char *const *examples;",
        "\tstd::size_t example_count;",
        "};",
        "",
        "// A library a documented function or COPY format requires: a build without it does not register the name.",
        "struct Requirement {",
        "\tconst char *name;",
        "\tconst char *library;",
        "};",
        "",
        "// clang-format off",
    ]
    for fragment in sorted(fragments.values(), key=lambda fragment: fragment.stem):
        if fragment.kind == "function":
            lines.append(f"inline constexpr const char *examples_{fragment.stem}[] = {{")
            lines.extend(f"\t{literal(example)}," for example in fragment.examples)
            lines.append("};")
    entries = []
    for name, fragment in documented:
        description = f"{fragment.summary} Full documentation: {DOCUMENTATION_ROOT}{fragment.url}"
        entries.append(
            f"{{{literal(name)}, {literal(fragment.group)}, {literal(description)}, "
            f"examples_{fragment.stem}, {len(fragment.examples)}}}"
        )
    lines += constexpr_array("Function", "functions", entries)
    lines += constexpr_array("const char *", "copy_formats", [literal(name) for name in copies])
    requirements = sorted((name, fragment.requires) for fragment in fragments.values() for name in fragment.names)
    lines += constexpr_array(
        "Requirement",
        "requirements",
        [f"{{{literal(name)}, {literal(library)}}}" for name, libraries in requirements for library in libraries],
    )
    lines += constexpr_array("const char *", "undocumented", [literal(name) for name in gaps])
    lines += ["// clang-format on", "} // namespace miint::reference::data", ""]
    return "\n".join(lines)


def write_if_changed(path, text):
    if path.exists() and path.read_text(encoding="utf-8") == text:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def report(problems):
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="the repository root (default: this script's repository)",
    )
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser(
        "build", help="write the C++ data header the extension compiles; reads only src/reference/"
    )
    build.add_argument("--output", type=Path, required=True, help="the header to write")
    commands.add_parser("check", help="validate everything; writes nothing")
    commands.add_parser("docs", help="rewrite the marked reference sections of docs/")
    args = parser.parse_args(argv)

    repository = Repository(args.root.resolve())
    if args.command == "build":
        owners = repository.check_names(repository.folders)
        repository.check_gaps(owners)
        if repository.problems:
            return report(repository.problems)
        write_if_changed(args.output, render_header(repository.fragments, repository.gaps))
        return 0

    groups = repository.groups()
    owners = repository.check_names(groups)
    outputs = repository.render_pages()
    if args.command == "docs":
        if repository.problems:
            return report(repository.problems)
        for page, text in outputs.items():
            write_if_changed(page, text)
        return 0

    repository.check_gaps(owners)
    repository.check_outlines(groups)
    repository.check_pages(outputs)
    for warning in repository.warnings():
        print(f"warning: {warning}", file=sys.stderr)
    return report(repository.problems)


if __name__ == "__main__":
    sys.exit(main())
