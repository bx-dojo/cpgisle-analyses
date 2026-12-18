# One 300-bp island at 0-based [2000,2300) in CpG-poor background (GC 40%).
"$MARCEELRF" finder -i input.fa --output tsv --criteria gardiner
echo "cpgisle ggf (union of qualifying 200-bp windows):"; "$CPGISLE" detect ggf -q input.fa | cut -f1-3
