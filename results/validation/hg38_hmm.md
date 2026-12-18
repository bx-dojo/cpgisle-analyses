cpgisle 0.3.2, 16 threads, 16 logical cores, Linux 7.0.0-44-generic

# Simulation: markov (1763 planted islands, 100 Mb)

| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|
| ucsc | 0.8780 | 0.999931 | 0.9928 | 0.9318 | 0.9329 | 0.8151 | 1.0000 | 1422 |
| ggf | 0.9972 | 0.995799 | 0.7187 | 0.8354 | 0.8448 | 0.9989 | 0.9339 | 1877 |
| takai-jones | 0.7737 | 0.998569 | 0.8534 | 0.8116 | 0.8107 | 0.4935 | 1.0000 | 854 |
| cpgcluster | 0.9748 | 0.999289 | 0.9365 | 0.9553 | 0.9550 | 0.9989 | 0.9913 | 1837 |
| hmm viterbi (default) | 0.9575 | 0.999957 | 0.9958 | 0.9763 | 0.9763 | 0.9807 | 1.0000 | 1728 |
| hmm posterior ≥ 0.5 | 0.9619 | 0.999964 | 0.9966 | 0.9789 | 0.9789 | 0.9966 | 1.0000 | 1762 |
| hmm posterior ≥ 0.9 | 0.9053 | 0.999999 | 0.9999 | 0.9502 | 0.9509 | 0.9932 | 1.0000 | 1775 |
| hmm viterbi, length ≥ 200 | 0.9360 | 0.999958 | 0.9959 | 0.9650 | 0.9651 | 0.9058 | 1.0000 | 1596 |
| hmm viterbi, hg38-fitted parameters | 0.9859 | 0.999891 | 0.9898 | 0.9878 | 0.9877 | 1.0000 | 1.0000 | 1762 |
| hmm viterbi, Baum–Welch on this genome | 0.9859 | 0.999890 | 0.9898 | 0.9878 | 0.9877 | 1.0000 | 1.0000 | 1762 |

# Simulation: genome (1767 planted islands, 100 Mb)

| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|
| ucsc | 0.9996 | 0.999788 | 0.9809 | 0.9901 | 0.9901 | 0.9989 | 1.0000 | 1740 |
| ggf | 0.9822 | 0.978930 | 0.3364 | 0.5012 | 0.5685 | 0.9994 | 0.2510 | 7463 |
| takai-jones | 0.6877 | 0.998629 | 0.8451 | 0.7583 | 0.7601 | 0.4493 | 0.9821 | 838 |
| cpgcluster | 0.9457 | 0.993079 | 0.5977 | 0.7325 | 0.7487 | 1.0000 | 0.4584 | 5085 |
| hmm viterbi (default) | 0.8169 | 0.997874 | 0.8069 | 0.8119 | 0.8099 | 0.7725 | 0.7829 | 1879 |
| hmm posterior ≥ 0.5 | 0.8498 | 0.996366 | 0.7178 | 0.7783 | 0.7785 | 0.9247 | 0.5632 | 3510 |
| hmm posterior ≥ 0.9 | 0.7604 | 0.997974 | 0.8032 | 0.7813 | 0.7792 | 0.8449 | 0.7000 | 2660 |
| hmm viterbi, length ≥ 200 | 0.7879 | 0.998074 | 0.8165 | 0.8019 | 0.8000 | 0.6604 | 0.8204 | 1526 |
| hmm viterbi, hg38-fitted parameters | 0.9745 | 0.983744 | 0.3947 | 0.5618 | 0.6147 | 0.9994 | 0.3001 | 6125 |
| hmm viterbi, Baum–Welch on this genome | 0.9907 | 0.764426 | 0.0437 | 0.0838 | 0.1815 | 1.0000 | 0.0270 | 68717 |

# Mean-length grid (Durbin tables, viterbi): per-base MCC markov / genome / mean

| island \ background | 5000 | 10000 | 30000 | 100000 |
|---|---|---|---|---|
| 300 | 0.9774 / 0.8070 / 0.8922 | 0.9768 / 0.8088 / 0.8928 | 0.9763 / 0.8099 / 0.8931 | 0.9744 / 0.8066 / 0.8905 |
| 600 | 0.9778 / 0.8067 / 0.8922 | 0.9771 / 0.8078 / 0.8925 | 0.9765 / 0.8080 / 0.8922 | 0.9747 / 0.8046 / 0.8896 |
| 1000 | 0.9776 / 0.8075 / 0.8926 | 0.9774 / 0.8085 / 0.8930 | 0.9761 / 0.8067 / 0.8914 | 0.9742 / 0.8049 / 0.8895 |
| 2000 | 0.9775 / 0.8080 / 0.8927 | 0.9772 / 0.8071 / 0.8921 | 0.9753 / 0.8060 / 0.8907 | 0.9735 / 0.8024 / 0.8879 |

# hg38 (-t 16, single runs)

| run | wall time, peak RSS | islands |
|---|---|---|
| viterbi | 3.09 s, 2451 MB | 61777 |
| posterior | 8.85 s, 2491 MB | 122616 |
| viterbi + track | 12.24 s, 2756 MB | 61777 |
| viterbi, unmasked | 4.16 s, 2643 MB | 87392 |
| ucsc | 1.41 s, 2155 MB | 30476 |

Agreement with the UCSC tables (UCSC = reference):

| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|
| hmm viterbi --mask soft vs cpgIslandExt | 0.9359 | 0.988782 | 0.3821 | 0.5426 | 0.5940 | 0.9689 | 0.4879 | 61777 |
| hmm posterior --mask soft vs cpgIslandExt | 0.9330 | 0.986541 | 0.3394 | 0.4977 | 0.5582 | 0.9860 | 0.2781 | 122616 |
| hmm viterbi unmasked vs cpgIslandExtUnmasked | 0.8249 | 0.988435 | 0.4304 | 0.5656 | 0.5904 | 0.7844 | 0.5220 | 87392 |
| cpgisle ucsc --mask soft vs cpgIslandExt | 1.0000 | 1.000000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 30476 |

Track: 19005993 bedGraph lines, 537M
bedGraphToBigWig: ok (105M bigWig)

# Baum–Welch on hg38 (--mask soft, from Durbin)

184.70 s, 2565 MB

 INFO Baum–Welch iteration 20: log-likelihood -1922601878.679663 (-1.31996619 per base); island length 216.2, background length 533.7
 INFO Baum–Welch iteration 21: log-likelihood -1922601727.366355 (-1.31996608 per base); island length 215.4, background length 531.0
 INFO Baum–Welch iteration 22: log-likelihood -1922601626.377341 (-1.31996601 per base); island length 214.7, background length 528.8

# cpgisle 0.3.2 hmm-fit baum_welch params=embedded max_iterations=100 tolerance=1e-7 genome=hg38_genome_soft.fa mask=soft break_n=1000 pseudocount=1
# Baum–Welch converged after 22 iterations (gain below 1e-7 per base); last log-likelihood -1922601626.377341


| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|
| hmm viterbi, Baum–Welch hg38 parameters vs cpgIslandExt | 0.9938 | 0.836192 | 0.0430 | 0.0825 | 0.1889 | 1.0000 | 0.0376 | 730247 |
