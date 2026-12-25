# cpgisle ucsc vs UCSC hg38 (chr21,chr22)

cpgisle 0.5.0, options: detect ucsc, inputs: chr21.fa.gz chr22.fa.gz

## --mask soft vs cpgIslandExt

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| chr21 | 446 | 446 | 446 | 446 (100.00%) | 446 (100.00%) |
| chr22 | 737 | 737 | 737 | 737 (100.00%) | 737 (100.00%) |
| **total** | 1183 | 1183 | 1183 | 1183 (100.00%) | 1183 (100.00%) |

Exact coordinate matches: 100.00% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     1183/1183 identical
  name    1183/1183 identical
  length  1183/1183 identical
  cpgNum  1183/1183 identical
  gcNum   1084/1183 identical   e.g. (chrom, start, end, ours, UCSC): ('chr21', '5020207', '5023177', '1995', '1996'); ('chr21', '6110220', '6112309', '1411', '1410'); ('chr21', '6466192', '6468557', '1583', '1582')
  perCpg  1183/1183 identical
  perGc   1183/1183 identical
  obsExp  1183/1183 identical

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 0


## --mask none vs cpgIslandExtUnmasked

| chrom | ours | UCSC | exact | ours→UCSC RO≥0.9 | UCSC→ours RO≥0.9 |
|---|---|---|---|---|---|
| chr21 | 754 | 754 | 754 | 754 (100.00%) | 754 (100.00%) |
| chr22 | 1078 | 1078 | 1078 | 1078 (100.00%) | 1078 (100.00%) |
| **total** | 1832 | 1832 | 1832 | 1832 (100.00%) | 1832 (100.00%) |

Exact coordinate matches: 100.00% of UCSC islands, 100.00% of ours.

Column agreement on exact matches:
  bin     1832/1832 identical
  name    1832/1832 identical
  length  1832/1832 identical
  cpgNum  1832/1832 identical
  gcNum   1718/1832 identical   e.g. (chrom, start, end, ours, UCSC): ('chr21', '5020207', '5023177', '2164', '2165'); ('chr21', '6466192', '6468557', '1678', '1679'); ('chr21', '8204753', '8260898', '34401', '34417')
  perCpg  1832/1832 identical
  perGc   1832/1832 identical
  obsExp  1831/1832 identical   e.g. (chrom, start, end, ours, UCSC): ('chr22', '32443223', '32443459', '0.89', '0.88')

only in cpgisle (exact coordinates): 0
only in UCSC (exact coordinates): 0


