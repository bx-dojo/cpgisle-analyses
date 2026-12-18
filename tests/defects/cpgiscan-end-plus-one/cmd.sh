# One 300-bp island (0-based [2000,2300)); CpGIScan with the GGF thresholds, cpgisle ggf.
"$CPGISCAN" --length 200 --gcc 50 --oe 0.6 input.fa | grep -v '^#'
echo "cpgisle ggf (0-based, half-open):"; "$CPGISLE" detect ggf -q input.fa | cut -f1-3
