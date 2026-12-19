#!/usr/bin/env python3
"""Convert one tool's native island output into a common table.

Usage: normalize_output.py FORMAT RAW OUT.tsv [NAME]

OUT.tsv columns (0-based, half-open coordinates):
    chrom start end length gc oe cpg
where length/gc/oe/cpg are the values the tool itself printed, as printed
("." when it prints none; gc as printed, a percentage or a fraction, see
`gc_scale`). Coordinate conventions per format are stated below; the audit
checks them by recomputing each island from the sequence.

Formats:
  cpgisle_tsv    cpgisle -f tsv (0-based half-open, rows with kind=island)
  cpglh          UCSC cpg_lh (1-based start, inclusive end)
  cpgiscan_gff   CpGIScan GFF (1-based inclusive; LENGTH, GCC, ObsCpG/ExpCpG, CpGNum)
  marceelrf_tsv  marceelrf/cpg finder --output tsv (start/end as printed; length column)
  emboss_embl    EMBOSS newcpgreport (EMBL feature table, 1-based inclusive)
  gff            GFF from EMBOSS -outfeat (1-based inclusive)
  emboss_seek    EMBOSS newcpgseek report (1-based inclusive)
  emboss_cpgreport  EMBOSS cpgreport report (-outfile; 1-based inclusive). Its -outfeat
                 GFF names every feature after the first record of a multi-record
                 input (docs/DEFECTS.md, emboss-cpgreport-gff-names), so the text
                 report is read; the record name comes from its "CPGREPORT of" line.
  cpgcluster     CpGcluster.pl table with the sequence name prepended (1-based inclusive)
  makecgi        makeCGI's data frame as written by scripts/makecgi_run.R (chr, start,
                 end 1-based inclusive; length, CpGcount, GCcontent, pctGC as a
                 fraction, obsExp)
"""
import re
import sys

NA = "."


def rows_cpgisle_tsv(lines):
    header = None
    for line in lines:
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            header = [h.lstrip("#") for h in f]
            continue
        r = dict(zip(header, f))
        if r["kind"] != "island":
            continue
        yield r["chrom"], int(r["start"]), int(r["end"]), r["length"], r["gc_fraction"], r["obs_exp"], r["cpg"]


def rows_cpglh(lines):
    # chrom, start (1-based), end, score, "CpG: n", then three numbers; the last is obs/exp.
    for line in lines:
        f = [x.strip() for x in line.rstrip("\n").split("\t")]
        if len(f) < 8:
            continue
        cpg = f[4].split(":")[1].strip()
        yield f[0], int(f[1]) - 1, int(f[2]), NA, f[5], f[7], cpg


def gff_fields(lines):
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 9:
            yield f


def rows_cpgiscan_gff(lines):
    for f in gff_fields(lines):
        attrs = dict(kv.strip().split("=", 1) for kv in f[8].split(";") if "=" in kv)
        yield (f[0], int(f[3]) - 1, int(f[4]), attrs.get("LENGTH", NA), attrs.get("GCC", NA),
               attrs.get("ObsCpG/ExpCpG", NA), attrs.get("CpGNum", NA))


def rows_gff(lines):
    for f in gff_fields(lines):
        yield f[0], int(f[3]) - 1, int(f[4]), NA, NA, NA, NA


def rows_marceelrf_tsv(lines):
    header = None
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
            continue
        r = dict(zip(header, f))
        yield r["seq_id"], int(r["start"]), int(r["end"]), r["length"], r["gc_percent"], r["obs_exp"], r["cg_count"]


def rows_emboss_embl(lines):
    name = None
    cur = None
    for line in lines:
        if line.startswith("ID   "):
            name = line.split()[1]
            continue
        m = re.match(r"FT   CpG island\s+(\d+)\.\.(\d+)", line)
        if m:
            if cur:
                yield cur
            cur = [name, int(m.group(1)) - 1, int(m.group(2)), NA, NA, NA, NA]
            continue
        if cur and line.startswith("FT  "):
            m = re.match(r"FT\s+/(size|Percent CG|ObsExp)=(\S+)", line)
            if m:
                cur[{"size": 3, "Percent CG": 4, "ObsExp": 5}[m.group(1)]] = m.group(2)
        elif cur and not line.startswith("FT  "):
            yield cur
            cur = None
    if cur:
        yield cur


def rows_emboss_seek(lines):
    name = None
    for line in lines:
        m = re.match(r"\s*NEWCPGSEEK of (\S+) from", line)
        if m:
            name = m.group(1)
            continue
        f = line.split()
        if len(f) == 6 and f[0].isdigit() and f[1].isdigit():
            yield name, int(f[0]) - 1, int(f[1]), NA, f[4], NA, f[3]


def rows_emboss_cpgreport(lines):
    name = None
    for line in lines:
        m = re.match(r"\s*CPGREPORT of (\S+) from", line)
        if m:
            name = m.group(1)
            continue
        f = line.split()
        if len(f) == 7 and f[1].isdigit() and f[2].isdigit():
            yield name, int(f[1]) - 1, int(f[2]), NA, NA, NA, NA


def rows_cpgcluster(lines):
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 8 or not f[2].isdigit():
            continue
        # name, CGI, From, To, Length, Count, OEratio, %G+C, ...
        yield f[0], int(f[2]) - 1, int(f[3]), f[4], f[7], f[6], f[5]


def rows_cpgifinder(lines):
    # "#SequenceID Start End", 1-based inclusive (every island starts with C and
    # ends with G read this way); no values printed.
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(f) < 3:
            continue
        yield f[0], int(f[1]) - 1, int(f[2]), NA, NA, NA, NA


def rows_cpgprod(lines):
    # seq_name, number, begin, end, length, G+C frequency, CpGo/e ratio, ...
    # 1-based inclusive; length, GC and o/e count A, C, G and T only (N excluded).
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 7 or not f[2].isdigit():
            continue
        yield f[0], int(f[2]) - 1, int(f[3]), f[4], f[5], f[6], NA


def rows_cpgifinder_split(lines):
    # CPGIFinder on N-free pieces named NAME__OFFSET (scripts/split_at_n.py).
    for chrom, start, end, *rest in rows_cpgifinder(lines):
        name, off = chrom.rsplit("__", 1)
        yield (name, start + int(off), end + int(off), *rest)


def rows_makecgi(lines):
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 8 or f[0] == "chr":
            continue
        # chr, start, end, length, CpGcount, GCcontent, pctGC, obsExp
        yield f[0], int(float(f[1])) - 1, int(float(f[2])), f[3], f[6], f[7], f[4]


def main():
    fmt, raw, out = sys.argv[1:4]
    rows = globals()["rows_" + fmt](open(raw, errors="replace"))
    with open(out, "w") as o:
        o.write("chrom\tstart\tend\tlength\tgc\toe\tcpg\n")
        for r in sorted(rows, key=lambda r: (r[0], r[1], r[2])):
            o.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
