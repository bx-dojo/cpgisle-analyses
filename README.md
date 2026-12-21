# cpgisle-analyses

Analyses comparing [cpgisle](https://github.com/bx-dojo/cpgisle), a
multithreaded CpG island detector with several published algorithms, with
the original tools and with experimentally defined reference sets. They
support a paper in preparation. Every number in the reports comes from the
workflow and scripts here.

Website: <https://bx-dojo.github.io/cpgisle-analyses/>, the reports as
pages, built from this repository by `.github/workflows/pages.yml`
(`scripts/site_pages.py`, `site/`).

## Reports

[`reports/tools.md`](reports/tools.md): the tools compared, the method each
implements, how it is run here, with links.

Analysis 1: cpgisle compared with the original tools.

| report | what it holds |
|---|---|
| [`reports/validation-hg38.md`](reports/validation-hg38.md) | the pinned cpgisle (0.3.2) against the UCSC tables and the original tools on hg38 |
| [`reports/diff-chr21.md`](reports/diff-chr21.md) | every installable tool on hg38 chr21 and on synthetic probes, with an audit of each island against its tool's stated criteria |
| [`reports/species-mm39-danRer11.md`](reports/species-mm39-danRer11.md) | the same comparisons on mouse (mm39) and zebrafish (danRer11) |
| [`reports/bench-hg38.md`](reports/bench-hg38.md) | speed and memory on hg38 chr21 and the whole of hg38, and cpgisle's thread scaling |
| [`docs/DEFECTS.md`](docs/DEFECTS.md) | defects of the original tools, each with a minimal input in `tests/defects/` |
| [`docs/TOOLS.md`](docs/TOOLS.md) | the tools compared, their pinned versions, and dated facts about installation and maintenance |

Analysis 2: every tool against reference sets of non-methylated regions
(Bio-CAP on hg19, mm9 and danRer7; the Human Methylation Atlas on hg38).

| report | what it holds |
|---|---|
| [`reports/refsets.md`](reports/refsets.md) | per-base and per-island scores of every run, the composition of the reference sets, and runs without a GC criterion |

## Layout

```
config/        pinned tools (tools.yaml), runs (runs.yaml), assemblies and accessions (config.yaml)
envs/          conda environments with lock files
workflow/      Snakemake workflow
scripts/       helpers called by the workflow (scripts/README.md)
results/       tables the reports cite
reports/       one report per analysis, each with the commands to reproduce it
tests/defects/ minimal inputs for the defect catalogue
docs/          tool inventory, defect catalogue, cpgisle 0.3.1 documentation snapshot
```

Downloads go to `data/` and intermediate files to `work/`; neither is in the
repository.

## Reproduce

```bash
mamba env create -p work/envs/workflow -f envs/workflow.yaml
# exact builds instead: mamba create -p work/envs/workflow --file envs/workflow.lock.txt
export PATH=$PWD/work/envs/workflow/bin:$PATH
snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 <target>
```

Targets: `validation`, `diff`, `probes`, `species`, `bench`, `refsets`,
`refsets_gcfree`, `measures` and `measures_cost`; each report names the
ones it uses. The workflow
downloads the assemblies, reference sets and tools itself and checks the
pinned tools against their SHA-256. The whole-genome runs need about 30 GB
of RAM, and some take many hours (CPGIFinder on a whole assembly); the
reports give machine, thread counts and run times.

## License

Code (workflow, scripts, environment files): MIT ([`LICENSE`](LICENSE)).
Text and figures: CC BY 4.0 ([`LICENSE-CC-BY-4.0.md`](LICENSE-CC-BY-4.0.md)).
`docs/cpgisle-0.3.1/` is a copy of cpgisle's documentation and keeps its
MIT license.
