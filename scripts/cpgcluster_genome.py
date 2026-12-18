#!/usr/bin/env python3
"""CpGcluster.pl and cpgisle `detect cpgcluster` on every sequence of a genome.

Usage: cpgcluster_genome.py GENOME.fa PERL CPGCLUSTER_PL CPGISLE WORKDIR JOBS THRESHOLDS.tsv OUT.tsv

GENOME.fa: uppercased multi-FASTA. CpGcluster.pl takes a directory of
single-sequence files, so each sequence is written to WORKDIR/<name>/ and
run there (JOBS at a time; about 3 GB of memory per job on hg38 chr1).
cpgisle runs once on the whole file (16 threads). THRESHOLDS.tsv is the output
of `cpgcluster_rule.py thresholds` for the same file.

OUT.tsv, one row per sequence: clusters reported by each tool, clusters with
identical coordinates, and whether the script's threshold differs from the
interpolated median (cpgcluster-median in docs/DEFECTS.md).
"""
import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def split(genome, workdir):
    names, f = [], None
    with open(genome) as fa:
        for line in fa:
            if line.startswith(">"):
                if f:
                    f.close()
                name = line[1:].split()[0]
                os.makedirs(f"{workdir}/{name}", exist_ok=True)
                f = open(f"{workdir}/{name}/{name}.fa", "w")
                names.append(name)
            f.write(line)
    if f:
        f.close()
    return names


def run_pl(perl, script, d, name):
    out = f"{d}/{name}_p50_CpGcluster.txt"
    if not os.path.exists(out):
        with open(f"{d}/run.log", "w") as log:
            subprocess.run([perl, script, d, "50", "1E-5"], cwd=d, stdout=log, stderr=log, check=True)
    rows = open(out).read().split("\n")[1:]
    return {(int(r.split("\t")[1]) - 1, int(r.split("\t")[2])) for r in rows if r.strip()}


def main():
    genome, perl, script, cpgisle, workdir, jobs, thr, out = sys.argv[1:9]
    workdir = os.path.abspath(workdir)
    names = split(genome, workdir)
    size = {n: os.path.getsize(f"{workdir}/{n}/{n}.fa") for n in names}
    with ThreadPoolExecutor(int(jobs)) as ex:  # largest first
        futs = {n: ex.submit(run_pl, perl, script, f"{workdir}/{n}", n) for n in sorted(names, key=lambda n: -size[n])}
        pl = {n: f.result() for n, f in futs.items()}
    ours = {n: set() for n in names}
    res = subprocess.run([cpgisle, "detect", "cpgcluster", "-q", "-f", "tsv", "--mask", "none", "-t", "16", genome],
                         capture_output=True, text=True, check=True)
    for line in res.stdout.splitlines():
        if not line.startswith("#"):
            f = line.split("\t")
            ours[f[0]].add((int(f[1]), int(f[2])))
    differ = {r["seq"]: r["differ"] for r in csv.DictReader(open(thr), delimiter="\t")}
    with open(out, "w") as o:
        o.write("seq\tclusters_cpgcluster_pl\tclusters_cpgisle\tidentical\tthreshold_differs\n")
        for n in names:
            o.write(f"{n}\t{len(pl[n])}\t{len(ours[n])}\t{len(pl[n] & ours[n])}\t{differ.get(n, 'NA')}\n")


if __name__ == "__main__":
    main()
