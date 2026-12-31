# Résout les deux programmes linéaires de lp_platitude.py en A = 199/100, α₀ = 2 (n = 100, L_p = L = 8)
# et sauve les solutions flottantes pour la certification exacte (certif_lp199.py).
import time, numpy as np, json
import lp_platitude as lp
t0 = time.time()
m, x, info, meta = lp.primal_bound(1.99, 2.0, 100, 8, return_sol=True)
idx, nfv, jA, H, N, D, Lp = meta
np.save('primal_x.npy', x)
print('primal', m, info, f'{time.time()-t0:.0f} s', flush=True)
v, hh, e = lp.dual_bound(1.99, 2.0, 100, 8)
np.save('dual_h.npy', hh)
print('dual', v, 'excess', e, f'{time.time()-t0:.0f} s', flush=True)
json.dump(dict(m=float(m), v=float(v), excess=float(e), jA=int(jA), H=int(H), N=int(N), nfv=int(nfv)), open('lp199.json', 'w'))
