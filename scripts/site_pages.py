#!/usr/bin/env python3
"""Pages for the cpgisle website, made from the reports of this repository.

Usage: python3 -I scripts/site_pages.py OUTDIR

Run in a clean clone of https://github.com/bx-dojo/cpgisle-analyses whose
HEAD is pushed: every page links its files to that commit. OUTDIR receives
index.md, one page per report in SECTIONS (its headings are the parts of the
menu) and SUMMARY.md, the chapter list of the mdBook in site/ (build: mdbook build site; the Pages workflow does both).

Each page is its report with these changes only:
- numbers with space-separated digit groups kept on one line (narrow no-break
  space), and so are ranges of numbers (word joiners around the en dash);
- a note at the end naming the report, the commit and the cpgisle
  version the numbers were measured with (the pinned one unless PAGES
  names another; none for a page without measurements);
- the branch the work was done on ("Branch `analysis/...`.") is left out,
  and so are the sections in DROP_SECTIONS (work items and checks of one
  cpgisle version against another: kept in the reports, not for users);
- the figures it shows are copied next to the page;
- a backticked path that exists in the repository at that commit becomes a
  link to it, and a backticked report of PAGES a link to its page.
Numbers and text are not touched.
"""
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = "https://github.com/bx-dojo/cpgisle-analyses"
SECTIONS = [
    # heading in the menu and the index, one sentence for the index, pages:
    # report, page, menu name, one line for the index[, cpgisle version of its numbers: None for no measurements]
    ("Comparisons",
     "cpgisle against the original tools of each CpG island method, and all tools "
     "against experimentally defined reference sets.", [
         ("reports/tools.md", "tools.md", "Tools",
          "each tool, its method and where to find it", None),
         ("reports/validation-hg38.md", "validation-hg38.md", "Validation on hg38",
          "cpgisle against the UCSC tables and the original tools"),
         ("reports/diff-chr21.md", "tools-hg38-chr21.md", "Tool differences",
          "every tool on human chr21 and on synthetic probes"),
         ("reports/species-mm39-danRer11.md", "tools-mouse-zebrafish.md", "Mouse and zebrafish",
          "the same comparisons on mouse and zebrafish"),
         ("reports/bench-hg38.md", "speed-memory.md", "Speed and memory",
          "run time, memory and thread scaling"),
         ("reports/refsets.md", "reference-sets.md", "Reference sets",
          "every tool against experimentally non-methylated regions"),
     ]),
    ("Island quality",
     "Reliable and doubtful islands told apart from the genome sequence alone.", [
         ("reports/island-quality.md", "copy-number.md", "Copy number",
          "copy number of an island's sequence in the genome, its cut-off and its limits"),
         ("reports/island-other-measures.md", "other-measures.md", "Other measures",
          "flank contrast, sequence diversity, CpG spacing, repeat annotation, groups, shuffled genomes"),
     ]),
]
PAGES = [page for _heading, _intro, pages in SECTIONS for page in pages]
DROP_SECTIONS = {"Open points", "Open for cpgisle", "Version checks"}  # kept in the reports, not on the site


def git(*args):
    return subprocess.run(["git", *args], check=True, capture_output=True, text=True).stdout


def drop_sections(text):
    out, skip = [], False
    for line in text.splitlines(keepends=True):
        if line.startswith("## "):
            skip = line[3:].strip() in DROP_SECTIONS
        if not skip:
            out.append(line)
    return "".join(out).rstrip("\n") + "\n"


def keep_numbers_whole(text):
    """Digit groups separated by a space (582 323) get a narrow no-break space,
    and the en dash of a range (0.65–0.70) a word joiner on each side, so a
    browser never breaks a number or a range across lines; code is left as
    it is."""
    def whole(x):
        x = re.sub(r"(?<=\d) (?=\d{3}(?!\w))", "\u202f", x)
        return re.sub(r"(?<=\d)–(?=\d)", "\u2060–\u2060", x)

    parts = re.split(r"(```.*?```|`[^`\n]*`)", text, flags=re.S)
    return "".join(x if i % 2 else whole(x) for i, x in enumerate(parts))


def link_paths(text, commit, files, dirs, pages):
    def repl(m):
        p = m.group(1)
        if p in pages:
            return f"[`{p}`]({pages[p]})"
        if p in files:
            return f"[`{p}`]({REPO}/blob/{commit}/{p})"
        if p.rstrip("/") in dirs:
            return f"[`{p}`]({REPO}/tree/{commit}/{p.rstrip('/')})"
        return m.group(0)

    parts = re.split(r"(^```.*?^```[^\n]*\n)", text, flags=re.S | re.M)
    for i in range(0, len(parts), 2):  # outside fenced code
        parts[i] = re.sub(r"`([A-Za-z0-9_.][A-Za-z0-9_./-]*)`", repl, parts[i])
    return "".join(parts)


def copy_figures(text, src, out):
    """Copy each figure of the report (a path relative to it) to OUTDIR and point to the copy."""
    def repl(m):
        fig = (src.parent / m.group(2)).resolve()
        shutil.copyfile(fig, out / fig.name)
        return f"![{m.group(1)}]({fig.name})"

    return re.sub(r"!\[([^\]]*)\]\((?!https?:)([^)\s]+)\)", repl, text)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = Path(sys.argv[1]).resolve()
    root = Path(git("rev-parse", "--show-toplevel").strip())
    if not git("remote", "get-url", "origin").strip().rstrip("/").removesuffix(".git").endswith("cpgisle-analyses"):
        sys.exit("run this in a clone of the public repository: links name its commits")
    if git("status", "--porcelain"):
        sys.exit("working tree not clean: the pages link to HEAD")
    commit = git("rev-parse", "HEAD").strip()
    if not git("branch", "-r", "--contains", commit).strip():
        sys.exit(f"{commit[:7]} is not on any remote branch: push it first")

    files = set(f for f in git("ls-files", "-z").split("\0") if f)
    dirs = {str(Path(*Path(f).parts[:i])) for f in files for i in range(1, len(Path(f).parts))}
    pages = {src: page for src, page, *_ in PAGES}
    tools = (root / "config/tools.yaml").read_text()
    version = re.search(r'^cpgisle:\n\s+version: "([^"]+)"', tools, re.M).group(1)
    short = commit[:7]

    out.mkdir(parents=True, exist_ok=True)
    index = ["# Analyses of CpG island detection with cpgisle\n"]
    titles = {}
    for src, page, _menu, _blurb, *v in PAGES:
        measured = v[0] if v else version
        text = (root / src).read_text()
        title, rest = text.split("\n", 1)
        rest = re.sub(r"Branch\s+`analysis/[^`]+`\.\s?", "", rest)
        rest = drop_sections(rest)
        rest = copy_figures(rest, root / src, out)
        rest = link_paths(rest, commit, files, dirs, pages)
        rest = keep_numbers_whole(rest)
        note = (f"\n---\n\n> Made from [`{src}`]({REPO}/blob/{commit}/{src}) at commit "
                f"[`{short}`]({REPO}/tree/{commit}) of cpgisle-analyses"
                + (f"; measured with cpgisle {measured}" if measured else "")
                + ". Later releases of cpgisle or of the other tools may differ.\n")
        (out / page).write_text(title + "\n" + rest.rstrip("\n") + "\n" + note)  # the note at the end: provenance, not for a first read
        titles[page] = title.lstrip("# ").strip()
    for heading, intro, section in SECTIONS:
        index.append(f"\n## {heading}\n\n{intro}\n\n| page | content |\n|---|---|\n")
        index += [f"| [{titles[page]}]({page}) | {blurb} |\n" for _src, page, _menu, blurb, *_ in section]
    index.append(
        f"\n---\n\n> These pages are the reports of [cpgisle-analyses]({REPO}), made at commit "
        f"[`{short}`]({REPO}/tree/{commit}). The numbers were measured with cpgisle "
        f"{version} (unless a page names another) and the tool versions each page names; "
        "every number comes from the workflow and scripts there, and each page gives the "
        "commands that reproduce it. cpgisle's own documentation is at "
        "<https://bx-dojo.github.io/cpgisle/>.\n")
    (out / "index.md").write_text("".join(index))
    summary = ["# Summary\n\n[Overview](index.md)\n"]
    for heading, _intro, section in SECTIONS:
        summary.append(f"\n# {heading}\n\n")
        summary += [f"- [{menu}]({page})\n" for _src, page, menu, *_ in section]
    (out / "SUMMARY.md").write_text("".join(summary))
    print(f"{len(PAGES) + 1} pages and SUMMARY.md from {short} in {out}")


if __name__ == "__main__":
    main()
