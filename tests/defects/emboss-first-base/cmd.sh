# newcpgreport with the GGF thresholds; then the values recomputed for the reported interval.
"$EMBOSS_BIN/newcpgreport" -sequence input.fa -window 200 -shift 1 -minlen 200 -minoe 0.6 -minpc 50 -outfile stdout -auto | grep -A4 'CpG island'
python3 -I - input.fa <<'PY'
import sys
s = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
def show(label, a, b, L):
    r = s[a:b]; c, g, k = r.count("C"), r.count("G"), r.count("CG")
    print(f"{label}: Sum C+G={c+g} Percent CG={100*(c+g)/L:.2f} ObsExp={k*L/(c*g):.4f}")
print("first base of 665..996:", s[664])
show("recomputed over 665..996 (length 332)", 664, 996, 332)
show("counts over 666..996, divided by length 332", 665, 996, 332)
PY
