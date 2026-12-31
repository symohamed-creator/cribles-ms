// tables30.hpp (module 30) — 4.C.69 : tables certifiées sur les premiers 7 ≤ p < Y = 10^7 et outils communs
// aux programmes cert_queue.cpp et cert_uniforme.cpp.
//   lnp[i] = ln p_i, Wp[i] = V(p_i) = Π_{7≤q<p_i}(1 − 1/q), S1p[i] = Σ_{7≤q<p_i} 1/q, S2p[i] = Σ_{7≤q<p_i} ln q/q : intervalles ;
//   Gf[Q] : minorant de G(Q) = Σ_{q ≤ Q, (q,30)=1} μ²(q)/φ(q), Q ≤ 10^7 (termes et sommes arrondis vers le bas) ;
//   cellules [c_j, c_{j+1}[ des entiers (largeur 1 au début, puis raison fixe) : nombre de premiers, plus petit et plus grand ;
//   sommes de Rankin : Σ_{7≤p<c_j} ln(1 + (p^α − 1)/p) ≤ Σ_{cellules} n_j · ln(1 + (pmax_j^α − 1)/pmin_j) ;
//   constantes γ, e^(−γ), ln Y, ln 1,5 (MPFR) ; restes de Dusart rM, rE ; Ein (série, reste majoré) ;
//   contrôle certifié de (4/15) ln y + 0,48 ≤ H(y) ≤ (4/15) ln y + 1 sur [1, 10^7], H(y) = Σ_{n ≤ y, (n,30)=1} 1/n.
#pragma once
#include "iv.hpp"
#include <vector>
#include <cstdint>
#include <cstring>
static const long Y = 10000000L, QT = 10000000L;
static std::vector<uint32_t> pr; static long np;
static std::vector<I> lnp, Wp, S1p, S2p;
static std::vector<double> Gf;
static I EG, EMG, LNY, LN15;
static double LNQT_LO;                                         // minorant de ln 10^7
struct Cells { std::vector<long> cb, cnt; std::vector<uint32_t> pmin, pmax; std::vector<I> lnmax; };
static long first_ge(double x){ long a = 0, b = np; while (a < b){ long m = (a + b) / 2; if ((double)pr[m] < x) a = m + 1; else b = m; } return a; }
static long first_gt(double x){ long a = 0, b = np; while (a < b){ long m = (a + b) / 2; if ((double)pr[m] <= x) a = m + 1; else b = m; } return a; }
// restes de Dusart, majorés ; L = minorant de ln x (les restes décroissent en x)
static double rMup(double Llo){ I L = iv(Llo); return (iv(0.1) / (L * L) + (iv(4.0) / iv(15.0)) / (L * L * L)).hi; }   // x > 10 372
static double rEup(double Llo){ I L = iv(Llo); return (iv(0.2) / L + iv(0.2) / (L * L)).hi; }                           // x > 3 594 641
// Ein(x) = ∫_0^x (e^s − 1)/s ds = Σ_{k≥1} x^k/(k·k!), x ≥ 0 : enveloppe certifiée
static I Ein_pt(double x){
  if (!(x >= 0)){ fprintf(stderr, "Ein : x < 0\n"); abort(); }
  int K = 40 + (int)(3 * x); I s = iv(0.0), t = iv(1.0);
  for (int k = 1; k <= K; k++){ t = t * iv(x) / iv((double)k); s = s + t / iv((double)k); }
  I r = t * iv(x) / iv((double)(K + 1)) / iv((double)(K + 1)) / (iv(1.0) - iv(x) / iv((double)(K + 2)));   // reste ≤ terme suivant / (1 − x/(K+2))
  return I{s.lo, (s + r).hi};
}
static double Ein_up(double x){ return Ein_pt(x).hi; }
static double Ein_lo(double x){ return Ein_pt(x).lo; }
// bornes de Dusart pour V(t) = Π_{7≤p<t}(1 − 1/p) = (15/4) Π_{p<t}(1 − 1/p), t ≥ 2973, données par λ = ln t (double exact)
static double Vlo_lam(double lam){ I L = iv(lam); return (iv(15.0) / iv(4.0) * EMG * (iv(1.0) - iv(0.2) / (L * L)) / L).lo; }
static double Vup_lam(double lam){ I L = iv(lam); I t = iexp(L); return (iv(15.0) / iv(4.0) * EMG * (iv(1.0) + iv(0.2) / (L * L)) / L * (iv(1.0) + iv(1.0) / (iv(t.lo) - iv(1.0)))).hi; }
static void build_cells(Cells &C, double ratio){
  C.cb.clear(); C.cb.push_back(7);
  while (C.cb.back() < Y){ long c = C.cb.back(); long nx = (long)std::ceil((double)c * ratio); if (nx <= c) nx = c + 1; if (nx > Y) nx = Y; C.cb.push_back(nx); }
  size_t nc = C.cb.size() - 1; C.cnt.assign(nc, 0); C.pmin.assign(nc, 0); C.pmax.assign(nc, 0);
  long i = 0;
  for (size_t j = 0; j < nc; j++){
    while (i < np && (long)pr[i] < C.cb[j + 1]){ if (!C.cnt[j]) C.pmin[j] = pr[i]; C.pmax[j] = pr[i]; C.cnt[j]++; i++; }
  }
  C.lnmax.assign(nc, iv(0.0)); for (size_t j = 0; j < nc; j++) if (C.cnt[j]) C.lnmax[j] = ilog(iv((double)C.pmax[j]));
}
// LP[j] ≥ Σ_{7≤p<c_j} ln(1 + (p^α − 1)/p), j = 0..nc
static void rankin_cells(const Cells &C, double alpha, std::vector<double> &LP){
  size_t nc = C.cnt.size(); LP.assign(nc + 1, 0.0); double acc = 0;
  for (size_t j = 0; j < nc; j++){
    if (C.cnt[j]){
      double num = iexpm1(iv(alpha) * C.lnmax[j]).hi;                  // pmax^α − 1, majoré
      double x = (iv(num) / iv((double)C.pmin[j])).hi;
      double t = (iv((double)C.cnt[j]) * ilog1p(iv(x))).hi;
      acc = up_(acc + t);
    }
    LP[j + 1] = acc;
  }
}
static void build_tables(bool verbose){
  long N = std::max(Y, QT);
  std::vector<uint32_t> spf(N + 1, 0);
  for (long i = 2; i <= N; i++) if (!spf[i]) for (long j = i; j <= N; j += i) if (!spf[j]) spf[j] = (uint32_t)i;
  for (long i = 7; i < Y; i++) if (spf[i] == i) pr.push_back((uint32_t)i);
  np = (long)pr.size();
  lnp.resize(np); Wp.resize(np + 1); S1p.resize(np + 1); S2p.resize(np + 1);
  Wp[0] = iv(1.0); S1p[0] = iv(0.0); S2p[0] = iv(0.0);
  for (long i = 0; i < np; i++){
    I p = iv((double)pr[i]); lnp[i] = ilog(p); I inv = iv(1.0) / p;
    Wp[i + 1] = Wp[i] * (iv(1.0) - inv); S1p[i + 1] = S1p[i] + inv; S2p[i + 1] = S2p[i] + lnp[i] * inv;
  }
  Gf.assign(QT + 1, 0.0); double s = 0;
  for (long n = 1; n <= QT; n++){
    if (n % 2 && n % 3 && n % 5){
      long m = n; double phi = 1; bool ok = true;
      while (m > 1){ long f = spf[m]; m /= f; if (m % f == 0){ ok = false; break; } phi *= (double)(f - 1); }
      if (ok) s = dn_(s + dn_(1.0 / phi));
    }
    Gf[n] = s;
  }
  EG = C_euler(); EMG = iexp(-EG); LNY = ilog(iv((double)Y)); LN15 = ilog(iv(1.5)); LNQT_LO = ilog(iv((double)QT)).lo;
  if (verbose) fprintf(stderr, "# tables : %ld premiers 7 ≤ p < 10^7 ; V(10^7) ∈ [%.12e, %.12e] ; G(10^7) ≥ %.9f\n", np, Wp[np].lo, Wp[np].hi, Gf[QT]);
}
// contrôle certifié : (4/15) ln y + 0,48 ≤ H(y) ≤ (4/15) ln y + 1 pour 1 ≤ y ≤ 10 000 001, H(y) = Σ_{n ≤ y, (n,30)=1} 1/n.
// Au-delà : H(y) = Σ_{d|30} μ(d)/d · Hfull(y/d) et Hfull(x) = ln x + γ + R(x), |R(x)| ≤ 1/x (x ≥ 1), d'où
// |H(y) − (4/15) ln y − C30| ≤ Σ_{d|30} 1/y = 8/y, C30 = (4/15) γ − Σ_{d|30} μ(d) ln d/d = 0,5925… : pour y ≥ 10^7, l'écart
// à C30 est < 10^(−6), et 0,48 < C30 − 10^(−6) < C30 + 10^(−6) < 1 (contrôlé en intervalles).
static bool check_H(double *mn_out, double *mx_out){
  I c = iv(4.0) / iv(15.0);
  double Hlo = 1.0, Hhi = 1.0, mn = 1e9, mx = 1.0;                 // y ∈ [1, 7[ : H = 1
  { I L7 = ilog(iv(7.0)); mn = dn_(1.0 - (c * L7).hi); }
  for (long n = 7; n <= 10000001L; n++){
    if (n % 2 == 0 || n % 3 == 0 || n % 5 == 0) continue;
    I L = ilog(iv((double)n));
    double before = dn_(Hlo - (c * L).hi);                       // limite à gauche en n : minorant
    if (before < mn) mn = before;
    I tt = iv(1.0) / iv((double)n); Hlo = dn_(Hlo + tt.lo); Hhi = up_(Hhi + tt.hi);
    double after = up_(Hhi - (c * L).lo);                         // valeur en n : majorant
    if (after > mx) mx = after;
  }
  // queue y ≥ 10^7 : C30 ± 8/y
  I C30 = c * C_euler() + ilog(iv(2.0)) / iv(2.0) + ilog(iv(3.0)) / iv(3.0) + ilog(iv(5.0)) / iv(5.0)
          - ilog(iv(6.0)) / iv(6.0) - ilog(iv(10.0)) / iv(10.0) - ilog(iv(15.0)) / iv(15.0) + ilog(iv(30.0)) / iv(30.0);
  double tlo = (C30 - iv(8e-7)).lo, thi = (C30 + iv(8e-7)).hi;
  if (tlo < mn) mn = tlo; if (thi > mx) mx = thi;
  *mn_out = mn; *mx_out = mx;
  return mn >= 0.48 && mx <= 1.0;
}
// minorant de G(Q) pour Q = e^t (t double exact, Q ≥ 1) : table si Q ≤ 10^7, sinon H(Q) ≥ (4/15) ln Q + 0,48
static double Glow(double t){
  if (t < 0) return 0.0;
  double g = (iv(4.0) / iv(15.0) * iv(t) + iv(0.48)).lo;
  if (t < LNQT_LO){ double q = std::floor(iexp(iv(t)).lo); if (q >= 1 && q <= (double)QT) g = std::max(g, Gf[(long)q]); }
  return g;
}
static double Glow_d(double t){                                   // même chose en double (présélection seulement)
  if (t < 0) return 0.0;
  double g = 4.0 * t / 15 + 0.48;
  if (t < LNQT_LO){ double q = std::floor(std::exp(t)); if (q >= 1 && q <= (double)QT) g = std::max(g, Gf[(long)q]); }
  return g;
}
