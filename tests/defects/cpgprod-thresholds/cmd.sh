# CpGProD on three synthetic sequences (block at 2000, flanks of AT), next to its documented
# definition read two ways: as written (GC > 0.5, o/e > 0.6, longer than 500) and inclusive
# (GC >= 0.5, o/e >= 0.6, length >= 500). 500-bp windows at step 1, o/e = CpG*ACGT/(C*G),
# union of passing windows, pieces less than 200 nt apart joined.
"$CPGPROD" input.fa out.CpG > /dev/null
echo "CpGProD (begin..end, 1-based; length):"; awk -F'\t' 'NR > 1 { print $1, $3 ".." $4, $5 }' out.CpG; rm -f out.CpG
python3 -I - input.fa <<'PY'
import sys
seqs, name = {}, None
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith(">"): name = l[1:]; seqs[name] = []
    else: seqs[name].append(l)
def islands(s, inclusive, W=500):
    ok = []
    for i in range(len(s) - W + 1):
        w = s[i:i + W]; c, g = w.count("C"), w.count("G"); t = sum(w.count(x) for x in "ACGT")
        k = sum(1 for j in range(W - 1) if w[j] == "C" and w[j + 1] == "G")
        if c * g == 0: continue
        if inclusive: p = 2 * (c + g) >= t and 5 * k * t >= 3 * c * g
        else: p = 2 * (c + g) > t and 5 * k * t > 3 * c * g
        if p: ok.append(i)
    reg = []
    for i in ok:
        if reg and i <= reg[-1][1]: reg[-1][1] = i + W
        elif reg and i - reg[-1][1] < 200: reg[-1][1] = i + W
        else: reg.append([i, i + W])
    return [(a + 1, b) for a, b in reg if (b - a >= 500 if inclusive else b - a > 500)]
for name, parts in seqs.items():
    s = "".join(parts)
    print(f"{name}: as documented (>) {islands(s, False)}; inclusive (>=) {islands(s, True)}")
PY
