import sys, time, json, numpy as np
import scipy.optimize as so
import lp_bord
_orig = so.linprog
def lp_ipm(*a, **k):
    k['method'] = 'highs-ipm'
    k['options'] = {'primal_feasibility_tolerance': 1e-10, 'dual_feasibility_tolerance': 1e-10}
    return _orig(*a, **k)
lp_bord.linprog = lp_ipm
A, n, L = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
t0 = time.time()
m, x, info, meta = lp_bord.primal_bord(A, 2.0, n, L, return_sol=True)
tag = f'primal_A{A:g}_n{n}_L{L}'
np.save(tag + '.npy', x); json.dump(dict(m=float(m), info=info, meta=meta), open(tag + '.json', 'w'))
print(f'{tag} (IPM): m ≥ {m:.6f} {info} ({time.time() - t0:.0f} s)', flush=True)
