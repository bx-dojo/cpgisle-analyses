#!/usr/bin/env python3
"""Which input formats each compared tool accepts, tested as a black box.

Usage: format_probe.py OUT.tsv

Two synthetic probes (work/probes/p01_single.fa and p06_len500.fa, made by
the workflow) are the test sequences. Each tool is first run on each probe
alone (plain FASTA, one record per file); the islands of those runs are the
expected result. Then each tool gets the same two records as
  multi    one plain FASTA file with both records
  gzip     the same file compressed with gzip (name ending in .fa.gz)
  2bit     the same records as a UCSC 2bit file (written here)
  stdin    the multi-record FASTA on standard input, with "-" as file name
           (EMBOSS: "stdin", its own name for standard input)
and its islands (normalised by scripts/normalize_output.py) are compared with
the expected ones. For the letters a tool accepts, the first probe (one
record, island at 1996-2296) is changed in three ways and compared with its
unchanged run:
  lowercase  the whole record in lowercase
  N          bases 501-510 replaced by N
  IUPAC      bases 501-510 replaced by the codes RYKMSWBDHV Result per tool and input: "yes" (the expected islands),
"no" with what happened instead, or "n/a" with the reason. Tools whose output
does not name the record (CpGcluster.pl names the file) are compared on
coordinates only.

Needs the tools installed by the workflow (data/tools/) and its conda
environments (.snakemake/conda/), as scripts/check_defects.sh does.
"""
import gzip
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
T = ROOT / "data/tools"
PROBES = ["p01_single", "p06_len500"]
TIMEOUT = 60
CPGISLE = T / "cpgisle" / re.search(r"^cpgisle:\n(?:  .*\n)*?  binary: (\S+)", (ROOT / "config/tools.yaml").read_text(), re.M).group(1)


def envbin(name):
    want = (ROOT / f"envs/{name}.yaml").read_bytes()
    for f in sorted((ROOT / ".snakemake/conda").glob("*.yaml")):
        if f.read_bytes() == want:
            return f.with_suffix("") / "bin"
    sys.exit(f"conda env for envs/{name}.yaml not found; run the workflow first")


EMBOSS = envbin("emboss")
PERL = envbin("cpgcluster") / "perl"
PY_CPGIFINDER = envbin("cpgifinder") / "python"
CPGIFINDER_DIR = T / "cpgifinder/repo"

# tool: (command with {fa} and {out}, normalize_output.py format, output names the record)
TOOLS = {
    "cpgisle": (f"{CPGISLE} detect ucsc --mask none -q -t 1 -f tsv {{fa}} -o {{out}}", "cpgisle_tsv", True),
    "cpg_lh": (f"{T}/cpg_lh/cpg_lh {{fa}} > {{out}}", "cpglh", True),
    "CpGIScan": (f"{T}/cpgiscan/cpgiscan -G {{out}} {{fa}}", "cpgiscan_gff", True),
    "marceelrf/cpg": (f"{T}/marceelrf_cpg/cpg finder -i {{fa}} --output tsv --threads 1 > {{out}}", "marceelrf_tsv", True),
    "EMBOSS newcpgreport": (f"{EMBOSS}/newcpgreport -sequence {{fa}} -outfile {{out}} -auto", "emboss_embl", True),
    # CpGcluster.pl takes a directory of FASTA files and writes one table per
    # file, named after the file; the file name is prepended as the record name.
    # Its directory must have no dot in its path (docs/DEFECTS.md, cpgcluster-dot-path).
    "CpGcluster.pl": ("d=$(mktemp -d {tmp}/cpgclusterXXXXXX) && cp {fa} $d/ && (cd $d && " + f"{PERL} {T}/cpgcluster/repo/CpGcluster.pl" +
                      " $d 50 1E-5 > run.log 2>&1); f=$(ls $d/*_p50_CpGcluster.txt 2>/dev/null | head -1); "
                      "s=$(basename {fa}); [ -n \"$f\" ] && sed \"s/^/${{s%%.*}}\\t/\" $f > {out}; rm -rf $d; [ -n \"$f\" ]",
                      "cpgcluster", False),
    "CPGIFinder": (f"cd {CPGIFINDER_DIR} && {PY_CPGIFINDER} CPGIFinder.py {{fa}} > {{out}}", "cpgifinder", True),
    "CpGProD": (f"{T}/cpgprod/CpGProD_Linux {{fa}} {{out}} > /dev/null", "cpgprod", True),
}


STDIN_NAME = {"EMBOSS newcpgreport": "stdin"}


def read_fasta(path):
    recs, name, seq = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line)
    recs.append((name, "".join(seq)))
    return recs


def write_fasta(path, recs):
    with open(path, "w") as o:
        for name, s in recs:
            o.write(f">{name}\n")
            for i in range(0, len(s), 60):
                o.write(s[i:i + 60] + "\n")


def blocks(s, pred):
    out, i = [], 0
    while i < len(s):
        if pred(s[i]):
            j = i
            while j < len(s) and pred(s[j]):
                j += 1
            out.append((i, j - i))
            i = j
        else:
            i += 1
    return out


def write_2bit(path, recs):
    """UCSC 2bit, version 0 (format as documented by UCSC: header, index,
    then per record its size, N blocks, mask blocks and 2-bit packed bases,
    T=0 C=1 A=2 G=3, first base in the high bits)."""
    code = {"T": 0, "C": 1, "A": 2, "G": 3}
    bodies = []
    for name, s in recs:
        nb = blocks(s, lambda c: c in "Nn")
        mb = blocks(s, str.islower)
        b = struct.pack("<II", len(s), len(nb))
        b += b"".join(struct.pack("<I", st) for st, _ in nb) + b"".join(struct.pack("<I", n) for _, n in nb)
        b += struct.pack("<I", len(mb))
        b += b"".join(struct.pack("<I", st) for st, _ in mb) + b"".join(struct.pack("<I", n) for _, n in mb)
        b += struct.pack("<I", 0)
        u = s.upper()
        packed = bytearray()
        for i in range(0, len(u), 4):
            chunk = u[i:i + 4].ljust(4, "T")
            v = 0
            for c in chunk:
                v = (v << 2) | code.get(c, 0)
            packed.append(v)
        bodies.append(b + bytes(packed))
    header = struct.pack("<IIII", 0x1A412743, 0, len(recs), 0)
    index_len = sum(1 + len(n) + 4 for n, _ in recs)
    off = len(header) + index_len
    index = b""
    for (name, _), body in zip(recs, bodies):
        index += struct.pack("<B", len(name)) + name.encode() + struct.pack("<I", off)
        off += len(body)
    with open(path, "wb") as o:
        o.write(header + index + b"".join(bodies))


def run(tool, fa, out, stdin_file=None):
    cmd, fmt, _ = TOOLS[tool]
    if out.exists():
        out.unlink()
    tmp = out.parent.parent / "tmp"
    tmp.mkdir(exist_ok=True)
    shell = cmd.format(fa=fa, out=out, tmp=tmp)
    env = dict(os.environ, PATH=f"{EMBOSS}:{os.environ['PATH']}")
    try:
        with open(stdin_file or os.devnull, "rb") as sin:
            p = subprocess.run(["bash", "-c", shell], stdin=sin, capture_output=True, timeout=TIMEOUT, env=env)
    except subprocess.TimeoutExpired:
        return None, f"no answer within {TIMEOUT} s"
    err = (p.stderr.decode(errors="replace").strip().splitlines() or [""])
    err = [l for l in err if l.strip() and not l.startswith(("python:", "perl:"))]
    msg = (err[-1] if err and err[0].startswith("Traceback") else err[0] if err else "")
    msg = msg.replace(str(ROOT) + "/", "")  # no local paths in committed results
    msg = "".join(c if c.isprintable() else "?" for c in msg)
    if p.returncode != 0:
        code = f"exit {p.returncode}" + (" (segmentation fault)" if p.returncode == 139 else "")
        return None, code + (f": {msg[:120]}" if msg else ", no output")
    if not out.exists():
        return None, "exit 0, no output file"
    norm = out.with_suffix(".norm.tsv")
    subprocess.run([sys.executable, "-I", str(ROOT / "scripts/normalize_output.py"), fmt, str(out), str(norm)], check=True)
    rows = [l.split("\t")[:3] for l in open(norm).read().splitlines()[1:]]
    return [(c, int(s), int(e)) for c, s, e in rows], msg


def compare(tool, got, expected):
    named = TOOLS[tool][2]
    key = (lambda r: r) if named else (lambda r: r[1:])
    if sorted(map(key, got)) == sorted(map(key, expected)):
        return "yes", "" if named else "islands as expected; the output names the file, not the record"
    if not got:
        return "no", "exit 0, no islands"
    names = sorted({r[0] for r in got})
    co = lambda rs: ", ".join(f"{a + 1}-{b}" for _, a, b in rs)  # 1-based inclusive
    return "no", (f"islands at {co(got)} in records named {', '.join(names)}; expected "
                  f"{co(expected)} in records {', '.join(sorted({r[0] for r in expected}))}")


def main():
    out_tsv = Path(sys.argv[1])
    work = ROOT / "work/formats"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    recs = [read_fasta(ROOT / f"work/probes/{p}.fa")[0] for p in PROBES]
    singles = []
    for name, s in recs:
        f = work / f"{name}.fa"
        write_fasta(f, [(name, s)])
        singles.append(f)
    multi = work / "multi.fa"
    write_fasta(multi, recs)
    with open(multi, "rb") as i, gzip.open(work / "multi.fa.gz", "wb") as o:
        shutil.copyfileobj(i, o)
    write_2bit(work / "multi.2bit", recs)
    inputs = [("multi", work / "multi.fa", None), ("gzip", work / "multi.fa.gz", None),
              ("2bit", work / "multi.2bit", None), ("stdin", "-", work / "multi.fa")]
    name0, s0 = recs[0]
    letters = [("lowercase", s0.lower()), ("N", s0[:500] + "N" * 10 + s0[510:]),
               ("IUPAC", s0[:500] + "RYKMSWBDHV" + s0[510:])]
    letter_files = []
    for label, seq in letters:
        (work / label).mkdir()
        f = work / label / f"{name0}.fa"
        write_fasta(f, [(name0, seq)])
        letter_files.append((label, f))
    lines = ["tool\tinput\tresult\tdetail"]
    for tool in TOOLS:
        tdir = work / "".join(c if c.isalnum() else "_" for c in tool)
        tdir.mkdir()
        expected, ok, first = [], True, None
        for i, f in enumerate(singles):
            got, msg = run(tool, f, tdir / f"single{i}.out")
            if got is None or not got:
                ok = False
                lines.append(f"{tool}\tsingle\tno\t{f.name}: {msg or 'no islands'}")
            else:
                expected += got
                first = got if i == 0 else first
        if not ok:
            continue
        lines.append(f"{tool}\tsingle\tyes\t{len(expected)} islands in the two one-record files")
        for label, fa, sin in inputs:
            if label == "stdin" and tool == "CpGcluster.pl":
                lines.append(f"{tool}\tstdin\tn/a\ttakes a directory of FASTA files")
                continue
            if label == "stdin":
                fa = STDIN_NAME.get(tool, "-")
            got, msg = run(tool, fa, tdir / f"{label}.out", sin)
            if got is None:
                lines.append(f"{tool}\t{label}\tno\t{msg}")
            else:
                res, detail = compare(tool, got, expected)
                lines.append(f"{tool}\t{label}\t{res}\t{detail}")
        for label, f in letter_files:
            got, msg = run(tool, f, tdir / f"{label}.out")
            if got is None:
                lines.append(f"{tool}\t{label}\tno\t{msg}")
            else:
                res, detail = compare(tool, got, first)
                lines.append(f"{tool}\t{label}\t{res}\t{detail}")
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
