#!/bin/sh
# reproduire.sh — 4.C.154 : vérifie l'encadrement certifié de m*(2), puis refait les deux certificats
# depuis les solutions flottantes fournies et les compare octet pour octet (environ 1 min 30).
# Les programmes linéaires eux-mêmes se relancent à part (voir LISEZMOI.md, 20 min en tout).
set -e
cd "$(dirname "$0")"
echo "== Vérification autonome des deux certificats"
python3 verifie_bord.py certificat_primal_A2_n80_L32.json certificat_dual_A2_n40_L16.json
T=$(mktemp -d)
cp certif_bord.py primal_A2_n80_L32.npy dual_A2_n40_L16.npy "$T"/
( cd "$T"
  echo "== Reconstruction du minorant (n = 80, L_p = 32)"
  python3 certif_bord.py primal primal_A2_n80_L32.npy 2 2 80 32
  echo "== Reconstruction du majorant (n = 40, L = 16, η = 1/10000)"
  python3 certif_bord.py dual dual_A2_n40_L16.npy 2 2 40 16 1 10000 certificat_dual_A2_n40_L16.json )
cmp "$T"/certificat_primal_A2_n80_L32.json certificat_primal_A2_n80_L32.json
cmp "$T"/certificat_dual_A2_n40_L16.json certificat_dual_A2_n40_L16.json
echo "== Certificats reconstruits identiques aux fichiers fournis"
rm -rf "$T"
