#!/bin/bash
# reproduire.sh — théorèmes 6 (MS-6, 4.C.61) et 6′ (MS-30, 4.C.69) : compile, relance les 18 certificats,
# puis compare aux sorties de référence (dossier sorties/). Environ 13 minutes sur deux cœurs (Xeon 2,3 GHz).
# Prérequis : g++ (testé : 13.3.0), libmpfr.so.6 (testé : 4.2.1) et libgmp.so.10 (testé : 6.3.0) ; pas besoin des en-têtes.
set -e
cd "$(dirname "$0")"
MP=${MPFR_SO:-/usr/lib/x86_64-linux-gnu/libmpfr.so.6}; GM=${GMP_SO:-/usr/lib/x86_64-linux-gnu/libgmp.so.10}
F="-O2 -ffp-contract=off"
for f in cert_exact cert_uniforme cert30_exact cert30_uniforme; do g++ $F -o $f $f.cpp $MP $GM; done
for f in cert_queue cert30_queue; do g++ $F -fopenmp -o $f $f.cpp $MP $GM; done
mkdir -p sorties_reproduites
run(){ local t0=$(date +%s); "$@" > "sorties_reproduites/$OUT.txt" 2> "sorties_reproduites/$OUT.err"; echo "code $? ; $(( $(date +%s) - t0 )) s" > "sorties_reproduites/$OUT.time"; }
set +e
OUT=cert_p4_exact_1e3_1e6   run ./cert_exact 4 1000 1e6 1.25 191 1476
OUT=cert_p4_exact_1e6_1e12  run ./cert_exact 4 1e6 1e12 1.05 191 1476
OUT=cert_p4_exact_1e12_1e18 run ./cert_exact 4 1e12 1e18 1.05 191 1476
OUT=cert_p3_exact_1e4_1e6   run ./cert_exact 3 1e4 1e6 1.25 191 1476
OUT=cert_p3_exact_1e6_1e12  run ./cert_exact 3 1e6 1e12 1.05 191 1476
OUT=cert_p3_exact_1e12_1e18 run ./cert_exact 3 1e12 1e18 1.05 191 1476
OUT=cert_p4_queue_41_500    run ./cert_queue 4 500 0.005
OUT=cert_p3_queue_41_500    run ./cert_queue 3 500 0.01
OUT=cert_p4_uniforme_500    run ./cert_uniforme 4 500 0.04
OUT=cert_p3_uniforme_500    run ./cert_uniforme 3 500 0.04 0.20
OUT=cert_p3_uniforme_500_a021 run ./cert_uniforme 3 500 0.04 0.21
OUT=c30_2e3_1e6   run ./cert30_exact 3 2e3 1e6 1.25 191 1476
OUT=c30_1e6_1e12  run ./cert30_exact 3 1e6 1e12 1.05 191 1476
OUT=c30_1e12_1e18 run ./cert30_exact 3 1e12 1e18 1.05 191 1476
OUT=q30_queue     run ./cert30_queue 3 500 0.01
OUT=u30_500       run ./cert30_uniforme 3 500 0.05 0.21
OUT=u30_500_a020  run ./cert30_uniforme 3 500 0.04 0.20
OUT=u30_500_a021  run ./cert30_uniforme 3 500 0.04 0.21
ok=0; ko=0
for f in sorties/*.txt sorties/*.err; do b=$(basename "$f"); if cmp -s "$f" "sorties_reproduites/$b"; then ok=$((ok+1)); else ko=$((ko+1)); echo "DIFFÈRE : $b"; fi; done
echo "fichiers identiques : $ok ; différents : $ko"
