#!/usr/bin/env Rscript
# makeCGI 1.0 on a FASTA file, set up as the package's archived README and
# example scripts describe (test-ecoli: rawdat.type "txt", no repeat file,
# L = 16; then count.CG(), calc.postprob() and makeCGI(cutoff)).
#
#   Rscript scripts/makecgi_run.R LIB SHIM FASTA WORKDIR OUT CUTOFF
#
# LIB    library holding makeCGI (rule install_makecgi, scripts/install_makecgi.sh)
# SHIM   scripts/makecgi_shim.R (the R_tabulate entry point that R >= 3.0.0 lacks)
# FASTA  one or more records. Each is written to WORKDIR/rawdata/ as a text
#        file without the header line: the "txt" reader takes a header line as
#        sequence and stops. All records go into one run, because makeCGI
#        fits its model to all of them together (observed: a probe gives
#        other island ends when run together with other probes).
# OUT    makeCGI's islands as it returns them (chr, start, end, length,
#        CpGcount, GCcontent, pctGC, obsExp; start and end 1-based inclusive),
#        tab separated, numbers without exponent notation.
# CUTOFF posterior probability threshold (0.95 in the example scripts, 0.99
#        for the authors' published lists).
#
# The per-bin counts of count.CG() are also written, as int32 in column-major
# order (CG, C, G, N), to WORKDIR/counts/<record>.int32 for the check in
# scripts/makecgi_count_check.py.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6)
options(scipen = 100)
lib <- normalizePath(args[1]); shim <- normalizePath(args[2]); fasta <- normalizePath(args[3])
work <- args[4]; cutoff <- as.numeric(args[6])
out <- file.path(normalizePath(dirname(args[5]), mustWork = TRUE), basename(args[5]))
suppressPackageStartupMessages({
  library(Biostrings)
  library(makeCGI, lib.loc = lib)
})
source(shim)
unlink(work, recursive = TRUE)
for (d in c("rawdata", "tmp", "results", "counts")) dir.create(file.path(work, d), recursive = TRUE)
seqs <- readDNAStringSet(fasta)
names(seqs) <- sub("\\s.*", "", names(seqs))
files <- list()
for (n in names(seqs)) {
  s <- as.character(seqs[[n]])
  starts <- seq(1, nchar(s), by = 60)
  writeLines(substring(s, starts, pmin(starts + 59, nchar(s))), file.path(work, "rawdata", paste0(n, ".txt")))
  files[[n]] <- paste0(n, ".txt")
}
rm(seqs); invisible(gc())
setwd(work)
.CGIoptions <- NULL
.CGIoptions$rawdat.type <- "txt"
.CGIoptions$files <- files
.CGIoptions$repeat.file <- NULL
.CGIoptions$rawdat.dir <- "rawdata"
.CGIoptions$tmpdir <- "tmp"
.CGIoptions$result.dir <- "results"
.CGIoptions$L <- 16
count.CG()
for (n in names(files)) {
  e <- new.env()
  load(file.path("tmp", paste0("Counts-", n, ".rda")), envir = e)
  x <- e$Counts
  storage.mode(x) <- "integer"
  writeBin(as.vector(x[, c("CG", "C", "G", "N")]), file.path("counts", paste0(n, ".int32")))
}
calc.postprob()
cgi <- makeCGI(cutoff)
write.table(cgi, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("makeCGI cutoff %s: %d islands\n", format(cutoff), nrow(cgi)), file = stderr())
