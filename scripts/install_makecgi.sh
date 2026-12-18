#!/usr/bin/env bash
# Install makeCGI 1.0 (archived tarball, config/tools.yaml) on current R.
#
#   scripts/install_makecgi.sh R_BIN_DIR TARBALL DEST_LIB
#
# The 2008 package has no NAMESPACE file, which R >= 3.0 requires. We add a
# generic one (load the package's compiled code, export every object, import
# BSgenome from Depends); written without reading the package sources
# (clean-room rule), from DESCRIPTION and the file list only. Nothing else in
# the package is changed. Its C code includes R_ext/RConverters.h, a header
# that current R no longer ships (observed from the compiler error); an empty
# header of that name is put on the include path of the build (R_MAKEVARS_USER).
# If the code used anything from it, compilation would fail.
set -euo pipefail
rbin=$(cd "$1" && pwd); tarball=$2; dest=$3
export PATH="$rbin:$PATH"   # the env's C compiler
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
tar xzf "$tarball" -C "$build"
cat > "$build/makeCGI/NAMESPACE" <<'NS'
useDynLib(makeCGI)
exportPattern(".")
import(BSgenome)
NS
mkdir -p "$build/shim/R_ext" "$dest"
: > "$build/shim/R_ext/RConverters.h"
printf 'CPPFLAGS += -I%s\n' "$build/shim" > "$build/Makevars"
export R_MAKEVARS_USER="$build/Makevars"
"$rbin/R" CMD INSTALL --no-test-load --library="$dest" "$build/makeCGI"
"$rbin/Rscript" -e "suppressPackageStartupMessages(library(makeCGI, lib.loc='$dest')); cat('makeCGI', as.character(packageVersion('makeCGI', lib.loc='$dest')), 'loaded; objects:', length(ls('package:makeCGI')), '\n')"
