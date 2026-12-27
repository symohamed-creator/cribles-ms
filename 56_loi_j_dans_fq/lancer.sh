#!/bin/sh
# Crible de F_q[T] pour un q donné, degré par degré de 2 à nmax ; une ligne de résultats par degré (avec la durée).
q=$1; nmax=$2
out=resultats/fq_$q.txt
: > $out
n=2
while [ $n -le $nmax ]; do
  s=$(date +%s.%N)
  ./fq $q $n | tr '\n' ' ' >> $out
  e=$(date +%s.%N)
  echo " temps $(echo "$e - $s" | bc)" >> $out
  n=$((n + 1))
done
