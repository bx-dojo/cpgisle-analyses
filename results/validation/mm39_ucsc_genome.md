# cpgisle ucsc vs UCSC mm39 (all)

cpgisle 0.3.2, options: detect ucsc, inputs: genome.fa.gz

## --mask soft vs cpgIslandExt

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| **total** | 15965 | 15965 | 15965 | 15965 (100.00%) | 15965 (100.00%) |

Exact coordinate matches: 100.00% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     15965/15965 identical
  name    15965/15965 identical
  length  15965/15965 identical
  cpgNum  15965/15965 identical
  gcNum   15313/15965 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '4561924', '4563896', '1241', '1240'); ('chr1', '9817785', '9818870', '594', '593'); ('chr1', '10302368', '10303653', '827', '828')
  perCpg  15965/15965 identical
  perGc   15965/15965 identical
  obsExp  15958/15965 identical   e.g. (chrom, start, end, ours, UCSC): ('chr3', '96267447', '96267686', '1.2', '1.19'); ('chr3', '96281083', '96281322', '1.2', '1.19'); ('chr5', '107871127', '107871940', '0.78', '0.77')

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 0


## --mask none vs cpgIslandExtUnmasked

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| **total** | 23793 | 23794 | 23793 | 23793 (100.00%) | 23793 (100.00%) |

Exact coordinate matches: 100.00% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     23793/23793 identical
  name    23793/23793 identical
  length  23793/23793 identical
  cpgNum  23793/23793 identical
  gcNum   22960/23793 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '10302368', '10303653', '954', '953'); ('chr1', '13442970', '13445018', '1533', '1534'); ('chr1', '22031227', '22032348', '783', '782')
  perCpg  23793/23793 identical
  perGc   23793/23793 identical
  obsExp  23786/23793 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '186794997', '186795316', '0.71', '0.72'); ('chr3', '96267447', '96267686', '1.2', '1.19'); ('chr3', '96281083', '96281322', '1.2', '1.19')

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 1
  1488	chr5	118375287	118375503	CpG: 16	216	16	152	14.8	70.4	0.6


