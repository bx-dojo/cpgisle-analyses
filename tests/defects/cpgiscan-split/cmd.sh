# A 600-bp block whose windows reach exactly O/E 0.65 at GC 65%; CpGIScan with the GGF thresholds.
"$CPGISCAN" --length 200 --gcc 50 --oe 0.6 input.fa | grep -v '^#' | cut -f1,4,5,9
echo "cpgisle ggf (0-based, half-open):"; "$CPGISLE" detect ggf -q input.fa | cut -f1-3
