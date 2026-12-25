# cpgisle ucsc vs UCSC hg38 (all)

cpgisle 0.5.0, options: detect ucsc, inputs: genome.fa.gz

## --mask soft vs cpgIslandExt

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| **total** | 30476 | 32038 | 30476 | 30476 (100.00%) | 30476 (95.12%) |

Exact coordinate matches: 95.12% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     30476/30476 identical
  name    30476/30476 identical
  length  30476/30476 identical
  cpgNum  30476/30476 identical
  gcNum   28271/30476 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '368792', '370063', '776', '777'); ('chr1', '827036', '828065', '656', '657'); ('chr1', '923590', '926252', '1920', '1919')
  perCpg  30476/30476 identical
  perGc   30476/30476 identical
  obsExp  30472/30476 identical   e.g. (chrom, start, end, ours, UCSC): ('chr7', '97024155', '97024668', '0.85', '0.86'); ('chr14', '93223579', '93223919', '0.77', '0.76'); ('chrX', '102599347', '102599599', '1.16', '1.15')

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 1562
  658	chr12	9569741	9570065	CpG: 26	324	26	237	16	73.1	0.6
  585	chr10_KN196480v1_fix	16057	16369	CpG: 35	312	35	231	22.4	74	0.84
  585	chr10_KN196480v1_fix	29615	31754	CpG: 157	2139	157	1290	14.7	60.3	0.83
  586	chr10_KN196480v1_fix	248458	248775	CpG: 37	317	37	214	23.3	67.5	1.03
  585	chr10_KN538367v1_fix	23519	24837	CpG: 147	1318	147	887	22.3	67.3	1.04
  585	chr10_KQ090021v1_fix	33546	34352	CpG: 62	806	62	500	15.4	62	0.8
  585	chr10_KQ090021v1_fix	77839	78663	CpG: 68	824	68	521	16.5	63.2	0.83
  585	chr10_KQ090021v1_fix	79943	80151	CpG: 24	208	24	149	23.1	71.6	0.92
  585	chr10_ML143354v1_fix	39324	40062	CpG: 104	738	104	538	28.2	72.9	1.06
  585	chr10_ML143354v1_fix	87305	87604	CpG: 21	299	21	207	14	69.2	0.61


## --mask none vs cpgIslandExtUnmasked

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| **total** | 55147 | 55149 | 55147 | 55147 (100.00%) | 55147 (100.00%) |

Exact coordinate matches: 100.00% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     55147/55147 identical
  name    55147/55147 identical
  length  55147/55147 identical
  cpgNum  55147/55147 identical
  gcNum   52479/55147 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '908919', '910503', '1162', '1163'); ('chr1', '923590', '926252', '2001', '2002'); ('chr1', '958933', '967274', '5754', '5755')
  perCpg  55147/55147 identical
  perGc   55147/55147 identical
  obsExp  55124/55147 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '113680478', '113680714', '0.89', '0.88'); ('chr1', '164459361', '164459649', '0.97', '0.98'); ('chr1', '225679673', '225679909', '0.89', '0.88')

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 2
  862	chr4	36374934	36375393	CpG: 36	459	36	332	15.7	72.3	0.6
  1015	chr5	56397816	56398065	CpG: 20	249	20	183	16.1	73.5	0.6


