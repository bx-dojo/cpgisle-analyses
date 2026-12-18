#!/usr/bin/env python3
"""CPGIFinder on a whole genome, split at N runs, within a memory budget.

Usage: cpgifinder_genome.py GENOME.fa PYTHON CPGIFINDER_PY WORKDIR MEM_GB JOBS OUT PIECES.tsv

CPGIFinder stops at the first N or lowercase base and reads one record per
file (docs/DEFECTS.md: cpgifinder-n-lowercase, cpgifinder-multi-record), so
each N-free piece is uppercased and written to WORKDIR/pieces/NAME__OFFSET.fa
(OFFSET: 0-based start of the piece), as scripts/split_at_n.py does. Pieces
run as separate processes from the repository directory (as its README
runs it), largest first, at most JOBS at a time, and a piece starts only when
the estimated memory of the running pieces stays within MEM_GB (a piece larger
than MEM_GB runs alone). Estimate: 0.16 GB per Mb plus 0.2 GB (measured
157 MB per Mb on 1, 4 and 18.8 Mb of hg38 chr21). Finished pieces are kept
(written to disk with fsync before they count as finished), so a rerun
resumes; a rerun checks every kept piece and output and redoes any that is
incomplete (a power loss can leave renamed files empty).

OUT: the pieces' outputs under one "#SequenceID Start End" header (format
cpgifinder_split in normalize_output.py maps coordinates back).
PIECES.tsv: per piece, length, wall seconds and maximum RSS (from /usr/bin/time).
"""
import os
import re
import subprocess
import sys
import time


def split(genome, d):
    os.makedirs(d, exist_ok=True)
    pieces, name, buf = [], None, []

    def flush():
        s = "".join(buf).upper()
        for m in re.finditer(r"[^N]+", s):
            p, seq = f"{name}__{m.start()}", m.group()
            path = f"{d}/{p}.fa"
            size = len(p) + 2 + len(seq) + -(-len(seq) // 60)
            if not os.path.exists(path) or os.path.getsize(path) != size:
                with open(path + ".part", "w") as out:
                    out.write(f">{p}\n")
                    for i in range(0, len(seq), 60):
                        out.write(seq[i:i + 60] + "\n")
                    durable(out)
                os.replace(path + ".part", path)
            pieces.append((p, m.end() - m.start()))

    for line in open(genome):
        if line.startswith(">"):
            if name is not None:
                flush()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name is not None:
        flush()
    return pieces


def durable(f):
    f.flush()
    os.fsync(f.fileno())


def finished(work, p):
    """A kept output counts only with its header and its /usr/bin/time line."""
    txt, tm = f"{work}/out/{p}.txt", f"{work}/out/{p}.time"
    if not (os.path.exists(txt) and os.path.exists(tm)):
        return False
    lines = open(tm).read().strip().splitlines()
    return open(txt).readline().startswith("#SequenceID") and bool(lines) and len(lines[-1].split("\t")) == 2


def main():
    genome, python, script, work, mem_gb, jobs, out, table = sys.argv[1:9]
    mem_gb, jobs, work = float(mem_gb), int(jobs), os.path.abspath(work)
    script = os.path.abspath(script)
    pieces = split(genome, f"{work}/pieces")
    os.makedirs(f"{work}/out", exist_ok=True)
    est = {p: 0.16 * n / 1e6 + 0.2 for p, n in pieces}
    todo = [p for p, n in sorted(pieces, key=lambda x: -x[1]) if not finished(work, p)]
    running = {}
    print(f"{len(pieces)} pieces, {len(todo)} to run, budget {mem_gb} GB, {jobs} jobs", flush=True)
    while todo or running:
        used = sum(est[p] for p in running)
        for p in list(todo):
            if len(running) >= jobs:
                break
            if used + est[p] <= mem_gb or not running:
                tmp = f"{work}/out/{p}.txt.part"
                proc = subprocess.Popen(
                    ["/usr/bin/time", "-f", "%e\t%M", "-o", f"{work}/out/{p}.time", python, script,
                     f"{work}/pieces/{p}.fa"],
                    cwd=os.path.dirname(script), stdout=open(tmp, "w"), stderr=open(f"{work}/out/{p}.log", "w"))
                running[p] = proc
                used += est[p]
                todo.remove(p)
        time.sleep(2)
        for p, proc in list(running.items()):
            if proc.poll() is None:
                continue
            del running[p]
            tmp = f"{work}/out/{p}.txt.part"
            first = open(tmp).readline()
            if proc.returncode != 0 or not first.startswith("#SequenceID"):
                for q in running.values():
                    q.kill()
                sys.exit(f"{p}: exit {proc.returncode}, first line {first!r}; see {work}/out/{p}.log")
            for f in (tmp, f"{work}/out/{p}.time"):
                with open(f, "a") as h:
                    durable(h)
            os.replace(tmp, f"{work}/out/{p}.txt")
            dfd = os.open(f"{work}/out", os.O_RDONLY)
            os.fsync(dfd)
            os.close(dfd)
            print(f"done {p} ({len(todo)} queued, {len(running)} running)", flush=True)
    with open(out, "w") as o, open(table, "w") as t:
        o.write("#SequenceID\tStart\tEnd\n")
        t.write("piece\tlength\twall_s\tmax_rss_kb\n")
        for p, n in pieces:
            for line in open(f"{work}/out/{p}.txt"):
                if not line.startswith("#"):
                    o.write(line)
            wall, rss = open(f"{work}/out/{p}.time").read().strip().splitlines()[-1].split("\t")
            t.write(f"{p}\t{n}\t{wall}\t{rss}\n")


if __name__ == "__main__":
    main()
