# Two records with CpGs. cpgreport's feature output (-outfeat, GFF) and its
# text report (-outfile) from the same run.
"$EMBOSS_BIN/cpgreport" -sequence input.fa -outfile report.txt -outfeat features.gff -auto 2> /dev/null
echo "GFF (-outfeat), sequence column and coordinates:"
grep -v '^#' features.gff | cut -f1,4,5
echo "text report (-outfile):"
grep -E "^CPGREPORT|^(first|second) " report.txt
rm -f report.txt features.gff
