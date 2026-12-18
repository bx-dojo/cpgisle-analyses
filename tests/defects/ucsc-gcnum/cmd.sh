# hg38 chr21:44,349,605-44,351,365 (uppercased). The UCSC table column gcNum comes from the awk step that
# cpg_lh's usage text documents: width*$7*0.01 with $7 the GC percentage printed to one decimal.
echo "cpg_lh:"; "$CPG_LH" input.fa
echo "documented post-processing (gcNum is column 8):"
"$CPG_LH" input.fa | awk '{$2 = $2 - 1; width = $3 - $2;
   printf("%s\t%d\t%s\t%s %s\t%s\t%s\t%0.0f\t%0.1f\t%s\t%s\n",
    $1, $2, $3, $5, $6, width, $6, width*$7*0.01, 100.0*2*$6/width, $7, $9);}'
python3 -I - input.fa <<'PY'
import sys
s = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
r = s[300:1461]
print(f"island [300,1461): length {len(r)}, C+G {r.count('C') + r.count('G')}")
PY
