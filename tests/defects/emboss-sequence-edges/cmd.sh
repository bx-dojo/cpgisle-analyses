# A 300-bp island at the very start (p09) and at the very end (p10) of a sequence.
echo "newcpgreport -window 200:"; "$EMBOSS_BIN/newcpgreport" -sequence input.fa -window 200 -shift 1 -minlen 200 -minoe 0.6 -minpc 50 -outfile stdout -auto | grep -E '^ID|CpG island'
echo "cpg_lh:"; "$CPG_LH" input.fa | cut -f1-3
