# One 300-bp island; marceelrf/cpg running sum vs sliding window, and UCSC cpg_lh.
echo "runningsum:"; "$MARCEELRF" finder -i input.fa --output tsv --criteria gardiner --algorithm runningsum
echo "slidingwindow:"; "$MARCEELRF" finder -i input.fa --output tsv --criteria gardiner
echo "cpg_lh:"; "$CPG_LH" input.fa | cut -f1-3
