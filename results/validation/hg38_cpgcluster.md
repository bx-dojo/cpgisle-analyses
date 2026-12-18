# cpgisle cpgcluster vs CpGcluster.pl (chr21,chr22)

cpgisle 0.3.1; CpGcluster.pl run as `perl CpGcluster.pl DIR 50 1E-5`, one uppercased FASTA per chromosome

| chrom | cpgisle | CpGcluster.pl | exact | only cpgisle | only CpGcluster.pl |
|---|---|---|---|---|---|
| chr21 | 3056 | 3056 | 3056 | 0 | 0 |
| chr22 | 2601 | 2601 | 2601 | 0 | 0 |
| **total** | 5657 | 5657 | 5657 | 0 | 0 |

CpG count identical: 5657/5657
p-value relative difference: median 6.3e-04, max 5.0e-03 (oracle prints 3 significant digits: rounding error up to 5e-3)
