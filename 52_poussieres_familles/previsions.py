import mpmath as mp, json, math, numpy as np
mp.mp.dps = 25
C = json.load(open('resultats/constantes.json'))
def I(k, X, a=2):
    return mp.quad(lambda t: 1 / mp.log(t) ** k, [a, 10, 100, 1e4, 1e6, 1e8, X] if X > 1e8 else [a, 10, 100, X])
def Isg(X):
    return mp.quad(lambda t: 1 / (mp.log(t) * mp.log(2 * t + 1)), [2, 10, 100, 1e4, 1e6, 1e8, X] if X > 1e8 else [2, 10, 100, X])
out = {}
for X in [10**k for k in range(3, 12)]:
    row = {
      'jumeaux': C['jumeaux'] * I(2, X), 'cousins': C['cousins'] * I(2, X), 'sexy': C['sexy'] * I(2, X),
      'sophie': C['sophie'] * Isg(X), 'triplet_026': C['triplet_026'] * I(3, X), 'triplet_046': C['triplet_046'] * I(3, X),
      'quadruplet': C['quadruplet'] * I(4, X)}
    out[X] = {k: float(v) for k, v in row.items()}
    print(X, {k: round(float(v)) for k, v in row.items()})
# polynômes : C × Σ_{n=1}^{N} 1/ln f(n) ≈ C × ∫_1^N dt / ln f(t) (+ petite correction)
for N in [10**k for k in range(3, 9)]:
    a = C['n2+1'] * mp.quad(lambda t: 1 / mp.log(t * t + 1), [1.5, 10, 100, 1e4, 1e6, N] if N > 1e6 else [1.5, 10, 100, N])
    b = C['euler41'] * mp.quad(lambda t: 1 / mp.log(t * t + t + 41), [0.5, 10, 100, 1e4, 1e6, N] if N > 1e6 else [0.5, 10, 100, N])
    out['poly_%d' % N] = {'n2+1': float(a), 'euler41': float(b)}
    print('poly', N, round(float(a)), round(float(b)))
json.dump({str(k): v for k, v in out.items()}, open('resultats/previsions.json', 'w'), indent=1)
