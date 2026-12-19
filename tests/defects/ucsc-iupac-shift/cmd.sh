# Probe p01_single, bases 1501-2800 (one planted island), as given and with one
# base 101 replaced by the IUPAC code R, by N, or base 601 (inside the island)
# replaced by Y. Every record has 1 300 positions.
echo "cpg_lh, standard output and error (sorted):"; "$CPG_LH" input.fa 2>&1 | sort
echo "exit status: $("$CPG_LH" input.fa > /dev/null 2>&1; echo $?)"
