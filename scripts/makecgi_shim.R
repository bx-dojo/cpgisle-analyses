# Run-time shim for makeCGI 1.0 on R >= 3.0.0 (sourced by scripts/makecgi_run.R
# after library(makeCGI)).
#
# makeCGI's count.CG() stops on current R with
#   "R_tabulate" not available for .C() for package "base"
# (call chain count.CG -> do.Count -> bins -> tabulate2, from R's traceback).
# R 3.0.0 replaced that non-API entry point (R NEWS, CHANGES IN R 3.0.0:
# "Several non-API entry points have been ... replaced by different non-API
# entry points (e.g., R_tabulate)"). The call in the error has the arguments
# of R 2.x's own tabulate(): (bin, length(bin), nbins, ans); that routine
# counted, for each k in 1..nbins, the elements of bin equal to k, which is
# what base::tabulate(bin, nbins) returns today.
#
# The shim gives makeCGI's tabulate2 a .C of its own: a call to R_tabulate is
# answered with base::tabulate(bin, nbins) in the fourth argument, and every
# other call goes to base::.C unchanged. Nothing in the installed package is
# changed. Written without reading makeCGI's source (clean-room rule): the
# function names and arguments are those printed by R's error and traceback.
#
# Check: scripts/makecgi_count_check.py compares makeCGI's per-bin counts with
# counts computed independently from the sequence
# (results/makecgi/hg38_chr21_count_check.txt).
local({
  ns <- asNamespace("makeCGI")
  shim_C <- function(.NAME, ...) {
    if (identical(.NAME, "R_tabulate")) {
      a <- list(...)
      ctrl <- names(a) %in% c("NAOK", "DUP", "PACKAGE", "ENCODING")
      args <- a[!ctrl]
      args[[4]] <- tabulate(args[[1]], args[[3]])
      return(args)
    }
    base::.C(.NAME, ...)
  }
  f <- get("tabulate2", envir = ns)
  e <- new.env(parent = ns)
  e$.C <- shim_C
  environment(f) <- e
  unlockBinding("tabulate2", ns)
  assign("tabulate2", f, envir = ns)
  lockBinding("tabulate2", ns)
})
