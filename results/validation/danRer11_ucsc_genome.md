# cpgisle ucsc vs UCSC danRer11 (all)

cpgisle 0.3.2, options: detect ucsc, inputs: genome.fa.gz

## --mask soft vs cpgIslandExt

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| **total** | 13673 | 13673 | 13673 | 13673 (100.00%) | 13673 (100.00%) |

Exact coordinate matches: 100.00% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     13673/13673 identical
  name    13673/13673 identical
  length  13673/13673 identical
  cpgNum  13673/13673 identical
  gcNum   13578/13673 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '713668', '714804', '656', '655'); ('chr1', '12763965', '12766420', '1411', '1412'); ('chr1', '40674506', '40677005', '1645', '1644')
  perCpg  13673/13673 identical
  perGc   13673/13673 identical
  obsExp  13670/13673 identical   e.g. (chrom, start, end, ours, UCSC): ('chr3', '58823533', '58823856', '1.1', '1.11'); ('chr6', '11981887', '11982233', '0.86', '0.87'); ('chr25_KZ115739v1_alt', '38092', '38377', '0.97', '0.98')

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 0


## --mask none vs cpgIslandExtUnmasked

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| **total** | 53471 | 53471 | 53471 | 53471 (100.00%) | 53471 (100.00%) |

Exact coordinate matches: 100.00% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     53471/53471 identical
  name    53471/53471 identical
  length  53471/53471 identical
  cpgNum  53471/53471 identical
  gcNum   50806/53471 identical   e.g. (chrom, start, end, ours, UCSC): ('chr1', '713668', '714804', '656', '655'); ('chr1', '4770106', '4771742', '1023', '1022'); ('chr1', '8508593', '8509793', '675', '674')
  perCpg  53471/53471 identical
  perGc   53471/53471 identical
  obsExp  53449/53471 identical   e.g. (chrom, start, end, ours, UCSC): ('chr2', '56880339', '56880559', '1.81', '1.82'); ('chr3', '54495431', '54495643', '1.32', '1.33'); ('chr3', '58823533', '58823856', '1.1', '1.11')

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 0


