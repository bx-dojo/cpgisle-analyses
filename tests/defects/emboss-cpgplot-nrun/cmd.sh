# Two 300-bp islands joined by 100 N; newcpgreport and cpgplot with the same parameters.
P="-window 200 -minlen 200 -minoe 0.6 -minpc 50"
echo "newcpgreport:"; "$EMBOSS_BIN/newcpgreport" -sequence input.fa $P -shift 1 -outfile stdout -auto | grep 'CpG island'
echo "cpgplot:"; "$EMBOSS_BIN/cpgplot" -sequence input.fa $P -outfile /dev/null -outfeat stdout -graph none -auto | grep -v '^#'
python3 -I -c "import sys; s=''.join(l.strip() for l in open('input.fa') if not l.startswith('>')); print('N run (1-based):', s.index('N')+1, '..', s.rindex('N')+1)"
