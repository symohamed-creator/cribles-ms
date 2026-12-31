// cert30_queue.cpp (module 30) — 4.C.69, partie analytique (p ≥ 10^18) : un P₃ par poids de Kuhn (mode 3) dans chaque
// colonne du MS-30 de chaque marche, en arithmétique d'intervalles (iv.hpp, tables30.hpp). Repris de 4.C.61 :
// crible par les premiers ≥ 7, X = (q² − p²)/30 ≥ (2/15)(p + 1), q ≤ 7,5 X + 1, H(y) = Σ_{n≤y,(n,30)=1} 1/n.
//
// Même borne que p4_queue.c et p3_queue.c, sous forme d'excès :
//   S(A,z)/X ≥ V(z) − Σ_{w ≤ ℓ < z} (V(ℓ)/ℓ)·e_ℓ − 2^(π(w)−3)/X,  e_ℓ = (1 + ε_ℓ)/κ_ℓ − 1,  κ_ℓ = V(ℓ)·G_ℓ(Q_ℓ),
//   mode 3 : W/X ≥ S(A,z)/X − ½ Σ_{z≤r<y} S(A_r,z)/X − ½ (1/(z − 1) + π(y)/X),  z·y³ ≥ q_hi², y² ≥ q_hi.
// Ce qui change par rapport aux programmes en double :
//  * toute quantité est un intervalle (ou un double arrondi du bon côté) ; Q_ℓ est le réel e^t, t = minorant certifié
//    de ½(ln ε + ln X_j − ln ℓ_max), de sorte que Q_ℓ² ℓ/X ≤ ε pour tout ℓ ≤ ℓ_max et tout X ≥ X_j ;
//  * les premiers w ≤ ℓ < 10^7 sont groupés en blocs de premiers consécutifs (ℓ_der ≤ 1,001 ℓ_prem) : sur un bloc,
//    Σ (V(ℓ)/ℓ) e_ℓ ≤ e_bloc · (V(ℓ_prem) − V(ℓ_suiv)) (télescopage exact), e_bloc majorant e_ℓ sur tout le bloc :
//    V(ℓ) ≥ V(ℓ_der), G_ℓ ≥ G_{ℓ_prem} ; au-delà de 10^7, blocs [e^λ, e^λ') de raison 1,002 en λ, Mertens et Abel ;
//  * q ≤ 7,5 X + 1 (toujours vrai : X = g(2p + g)/30 ≥ (2/15)(q − 1)), au lieu du lemme de Dusart sur les intervalles ;
//  * ε, la minoration de κ (K1/K4, K2, K3) et α sont choisis en double ; seule la borne choisie est évaluée en intervalles.
//   ./cert_queue mode LMAX pas [p_départ]
// Compilation : g++ -O2 -ffp-contract=off -fopenmp -o cert30_queue cert30_queue.cpp libmpfr.so.6 libgmp.so.10
#include "tables30.hpp"
#include <omp.h>
static const int NA = 48; static double alpha_[NA];
static Cells C; static std::vector<std::vector<double>> LPc; static double LPY[NA];
static long iw; static int pw;                                   // w = 191 : premiers 7 ≤ p < w au nombre de pw
struct Blk { long i0, i1; }; static std::vector<Blk> blocks;
enum { K1 = 1, K2 = 2, K3 = 3, K4 = 4 };
struct Choice { int k, m, a; double val; };
static double EGd, EMGd, LNYd;
static long cell_ge(long x){ long a = 0, b = (long)C.cb.size() - 1; while (a < b){ long m = (a + b) / 2; if (C.cb[m] < x) a = m + 1; else b = m; } return a; }
static double rM_d(double L){ return 0.1 / (L * L) + 4.0 / (15 * L * L * L); }
static double rE_d(double L){ return 0.2 / L + 0.2 / (L * L); }
static double Ein_d(double x){ double s = 0, t = 1; for (int k = 1; k < 400; k++){ t *= x / k; double d = t / k; s += d; if (d < 1e-17 * s && k > x) break; } return s; }
static int lneps_list(double lnX, double *out){
  static const double fixed[] = {0, -0.25, -0.5, -0.75, -1, -1.25, -1.5, -2, -2.5, -3, -3.5, -4, -5, -6, -7, -8, -10, -12, -15, -20, -25, -30, -40};
  int n = 0; for (unsigned k = 0; k < sizeof fixed / sizeof *fixed; k++) out[n++] = fixed[k];
  for (int k = 1; k <= 10; k++) out[n++] = -0.05 * k * lnX;
  return n;
}
// ---------- sommes certifiées sur les premiers de [e^la, e^lb] : S1 ≥ Σ 1/p, S2 ≤ Σ ln p/p ----------
static void sums_cert(double la, double lb, double *S1, double *S2){
  if (la >= LNY.hi){
    *S1 = up_(ilog(iv(lb) / iv(la)).hi + up_(2 * rMup(la)));
    *S2 = std::max(0.0, (iv(lb) - iv(la) - iv(2.0) * iv(rEup(la))).lo); return;
  }
  I ea = iexp(iv(la)), eb = iexp(iv(lb));
  long a1 = first_ge(ea.lo), a2 = first_ge(ea.hi);              // a1 : début élargi (S1), a2 : début resserré (S2)
  if (eb.hi < (double)Y){
    long b1 = first_gt(eb.hi), b2 = first_gt(eb.lo);
    *S1 = b1 > a1 ? (S1p[b1] - S1p[a1]).hi : 0.0; *S2 = b2 > a2 ? std::max(0.0, (S2p[b2] - S2p[a2]).lo) : 0.0; return;
  }
  *S1 = up_((S1p[np] - S1p[a1]).hi + up_(std::max(0.0, ilog(iv(lb) / LNY).hi) + up_(2 * rMup(LNY.lo))));
  long b2 = first_gt(std::min(eb.lo, (double)(Y - 1)));
  double s2 = b2 > a2 ? std::max(0.0, (S2p[b2] - S2p[a2]).lo) : 0.0;
  if (eb.lo > (double)Y) s2 = dn_(s2 + std::max(0.0, (iv(lb) - LNY - iv(2.0) * iv(rEup(LNY.lo))).lo));
  *S2 = s2;
}
static void sums_d(double la, double lb, double *S1, double *S2){   // même chose en double (présélection)
  if (la >= LNYd){ *S1 = log(lb / la) + 2 * rM_d(la); *S2 = (lb - la) - 2 * rE_d(la); return; }
  long a = first_ge(exp(la)); double eb = exp(lb);
  if (eb < (double)Y){ long b = first_gt(eb); *S1 = b > a ? S1p[b].lo - S1p[a].lo : 0; *S2 = b > a ? S2p[b].lo - S2p[a].lo : 0; return; }
  *S1 = (S1p[np].lo - S1p[a].lo) + log(lb / LNYd) + 2 * rM_d(LNYd); *S2 = (S2p[np].lo - S2p[a].lo) + (lb - LNYd) - 2 * rE_d(LNYd);
}
static double hK2_cert(double tp, double S1, double S2){ I L = iv(tp), c = iv(4.0) / iv(15.0); return (c * L + iv(0.48) - (iv(S1) * (c * L + iv(1.0)) - c * iv(S2))).lo; }
static double hK2_d(double tp, double S1, double S2){ const double c = 4.0 / 15; return c * tp + 0.48 - (S1 * (c * tp + 1) - c * S2); }
// ---------- blocs de premiers [i0, i1) sous 10^7 ----------
static Choice pick_exact(long i0, long i1, double lnXm, const double *le, int ne){
  double la = lnp[i0].lo, lb = lnp[i1 - 1].lo, Vb = Wp[i1 - 1].lo, rho = Wp[i1 - 1].lo / Wp[i0].lo; long ja = cell_ge(pr[i0]);
  Choice best{-1, 0, 0, 1e300};
  for (int k = 0; k < ne; k++){
    double t = 0.5 * (le[k] + lnXm - lb); if (t < 0) continue;
    double ope = 1 + exp(le[k]);
    auto consider = [&](double kap, int m, int a){ if (!(kap > 0)) return; if (kap > 1) kap = 1; double e = ope / kap - 1; if (e < best.val) best = Choice{k, m, a, e}; };
    if (t < la){ consider(Vb * Glow_d(t), K1, 0); continue; }
    consider(Vb * Gf[pr[i0] - 1], K4, 0);
    double tp = std::min(t, M_E * la), S1, S2; sums_d(la, tp, &S1, &S2); consider(Vb * hK2_d(tp, S1, S2), K2, 0);
    double vv = t / la, bs = log(vv * log(vv) + 1.5) + 0.3;
    for (int a = 0; a < NA; a++){
      double be = alpha_[a] * la; if (be < 0.5 * bs || be > 2.0 * bs) continue;
      consider(rho * (1 - exp(-alpha_[a] * t + LPc[a][ja])), K3, a);
    }
  }
  return best;
}
static double e_exact_cert(long i0, long i1, I lnX, double le, int m, int a){
  double t = ((iv(le) + lnX - lnp[i1 - 1]) / iv(2.0)).lo;       // Q = e^t : Q² ℓ/X ≤ ε pour ℓ ≤ ℓ_der, X ≥ X_j
  if (t < 0) return 1e300;
  double ope = (iv(1.0) + iexp(iv(le))).hi, Vb = Wp[i1 - 1].lo, kap = -1;
  uint32_t la = pr[i0];
  if (m == K1){ if (!(t < lnp[i0].lo)) return 1e300; kap = (iv(Vb) * iv(Glow(t))).lo; }                    // Q < ℓ : G_ℓ(Q) = G(Q)
  else if (m == K4){ if (!(t >= ilog(iv((double)la - 1)).hi)) return 1e300; kap = (iv(Vb) * iv(Gf[la - 1])).lo; }   // G_ℓ(Q) ≥ G(ℓ_prem − 1)
  else if (m == K2){
    if (!(t >= lnp[i0].hi)) return 1e300;
    double tp = std::min(t, M_E * lnp[i0].lo), S1, S2; sums_cert(lnp[i0].lo, tp, &S1, &S2);
    // (sums_cert part de e^{ln ℓ_prem, arrondi bas} : ensemble élargi pour S1, resserré pour S2 — voir sums_cert)
    kap = (iv(Vb) * iv(hK2_cert(tp, S1, S2))).lo;
  } else if (m == K3){
    double rho = (Wp[i1 - 1] / Wp[i0]).lo; double LP = LPc[a][cell_ge(la)];
    kap = (iv(rho) * (iv(1.0) - iexp(-(iv(alpha_[a]) * iv(t)) + iv(LP)))).lo;
  }
  if (!(kap > 0)) return 1e300; if (kap > 1) kap = 1;
  return (iv(ope) / iv(kap) - iv(1.0)).hi;
}
// ---------- blocs [e^λ0, e^λ1) au-delà de 10^7 ----------
static Choice pick_block(double l0, double l1, double lnXm, const double *le, int ne){
  double t0 = exp(l0), Vlo1 = 3.75 * EMGd * (1 - 0.2 / (l1 * l1)) / l1, lt = log(t0 - 1);
  double rho = exp(-log(l1 / l0) - 2 * rM_d(l0) - 1 / (t0 - 1));
  Choice best{-1, 0, 0, 1e300};
  for (int k = 0; k < ne; k++){
    double t = 0.5 * (le[k] + lnXm - l1); if (t < 0) continue;
    double ope = 1 + exp(le[k]);
    auto consider = [&](double kap, int m, int a){ if (!(kap > 0)) return; if (kap > 1) kap = 1; double e = ope / kap - 1; if (e < best.val) best = Choice{k, m, a, e}; };
    consider(Vlo1 * Glow_d(std::min(t, lt)), K4, 0);
    if (t < l0) continue;
    double tp = std::min(t, M_E * l0), S1 = log(tp / l0) + 2 * rM_d(l0), S2 = (tp - l0) - 2 * rE_d(l0);
    consider(Vlo1 * hK2_d(tp, S1, S2), K2, 0);
    double vv = t / l0, bs = log(vv * log(vv) + 1.5) + 0.3;
    for (int a = 0; a < NA; a++){
      double be = alpha_[a] * l0; if (be < 0.5 * bs || be > 2.0 * bs) continue;
      double al = alpha_[a], LPr = LPY[a] + Ein_d(al * l0) - Ein_d(al * LNYd) + 2 * expm1(al * l0) * rM_d(LNYd);
      consider(rho * (1 - exp(-al * t + LPr)), K3, a);
    }
  }
  return best;
}
static double e_block_cert(double l0, double l1, I lnX, double le, int m, int a){
  double t = ((iv(le) + lnX - iv(l1)) / iv(2.0)).lo; if (t < 0) return 1e300;
  double ope = (iv(1.0) + iexp(iv(le))).hi, Vlo1 = Vlo_lam(l1), kap = -1;
  I t0 = iexp(iv(l0));
  if (m == K4){ double lt = ilog(iv(t0.lo) - iv(1.0)).lo; kap = (iv(Vlo1) * iv(Glow(std::min(t, lt)))).lo; }   // K1 ou K4
  else if (m == K2){
    if (!(t >= l0)) return 1e300;
    double tp = std::min(t, M_E * l0);
    double S1 = up_(ilog(iv(tp) / iv(l0)).hi + up_(2 * rMup(l0)));
    double S2 = std::max(0.0, (iv(tp) - iv(l0) - iv(2.0) * iv(rEup(l0))).lo);
    kap = (iv(Vlo1) * iv(hK2_cert(tp, S1, S2))).lo;
  } else if (m == K3){
    double rho = iexp(-ilog(iv(l1) / iv(l0)) - iv(2.0) * iv(rMup(l0)) - iv(1.0) / (iv(t0.lo) - iv(1.0))).lo;
    double al = alpha_[a];
    double LPr = (iv(LPY[a]) + iv(Ein_up((iv(al) * iv(l0)).hi)) - iv(Ein_lo((iv(al) * LNY).lo)) + iv(2.0) * iexpm1(iv(al) * iv(l0)) * iv(rMup(LNY.lo))).hi;
    kap = (iv(rho) * (iv(1.0) - iexp(-(iv(al) * iv(t)) + iv(LPr)))).lo;
  }
  if (!(kap > 0)) return 1e300; if (kap > 1) kap = 1;
  return (iv(ope) / iv(kap) - iv(1.0)).hi;
}
// ---------- borne certifiée de S(A, z)/X, z = e^lamz (crible par tous les premiers < z) ----------
static double borne_S(I lnX, double Xd, double lamz, double *parts){
  double lnXm = 0.5 * (lnX.lo + lnX.hi), le[64]; int ne = lneps_list(lnXm, le);
  I ez = iexp(iv(lamz)); long iend; double Vz;
  if (ez.hi < (double)Y){ long a = first_ge(ez.lo), b = first_ge(ez.hi); if (a != b){ fprintf(stderr, "premier ambigu en z\n"); exit(4); } iend = a; Vz = Wp[iend].lo; }
  else { iend = np; Vz = Vlo_lam(lamz); }
  // blocs de premiers w ≤ ℓ < min(z, 10^7)
  long nb = 0; while (nb < (long)blocks.size() && blocks[nb].i0 < iend) nb++;
  double part[2] = {0, 0}; int fails = 0;
  #pragma omp parallel num_threads(2)
  {
    int th = omp_get_thread_num(); double acc = 0;
    #pragma omp for schedule(dynamic, 64)
    for (long b = 0; b < nb; b++){
      long i0 = blocks[b].i0, i1 = std::min(blocks[b].i1, iend);
      Choice c = pick_exact(i0, i1, lnXm, le, ne);
      double e = c.k >= 0 ? e_exact_cert(i0, i1, lnX, le[c.k], c.m, c.a) : 1e300;
      if (e > 1e299){                                             // repli : toutes les combinaisons, certifiées
        for (int k = 0; k < ne; k++) for (int m = 1; m <= 4; m++) for (int a = 0; a < (m == K3 ? NA : 1); a++) e = std::min(e, e_exact_cert(i0, i1, lnX, le[k], m, a));
      }
      if (e > 1e299){
        #pragma omp atomic
        fails++;
        continue;
      }
      if (e < 0) e = 0;                                            // e_ℓ ≥ 0 (κ ≤ 1, 1 + ε ≥ 1)
      acc = up_(acc + up_(e * (Wp[i0] - Wp[i1]).hi));
    }
    part[th] = acc;
  }
  if (fails){ fprintf(stderr, "%d blocs sans borne\n", fails); return -1e300; }
  double Sx = up_(part[0] + part[1]);
  // blocs au-delà de 10^7
  double Sb = 0, Ab = 0;
  if (iend == np && lamz > LNY.lo){
    std::vector<double> l0s; double l = LNY.lo;
    while (l < lamz){ l0s.push_back(l); double l1 = std::min(lamz, l * 1.002); if (l1 - l < 1e-9) l1 = lamz; l = l1; }
    long B = (long)l0s.size(); std::vector<double> g(B), dl(B);
    int f2 = 0;
    #pragma omp parallel for num_threads(2) schedule(dynamic, 16)
    for (long b = 0; b < B; b++){
      double l0 = l0s[b], l1 = b + 1 < B ? l0s[b + 1] : lamz;
      Choice c = pick_block(l0, l1, lnXm, le, ne);
      double e = c.k >= 0 ? e_block_cert(l0, l1, lnX, le[c.k], c.m, c.a) : 1e300;
      if (e > 1e299) for (int k = 0; k < ne; k++) for (int m = 2; m <= 4; m++) for (int a = 0; a < (m == K3 ? NA : 1); a++) e = std::min(e, e_block_cert(l0, l1, lnX, le[k], m, a));
      if (e > 1e299){
        #pragma omp atomic
        f2++;
      }
      if (e < 0) e = 0;
      g[b] = up_(Vup_lam(l0) * e);                                // V(ℓ) ≤ V(t0) pour ℓ ≥ t0
      dl[b] = ilog(iv(l1) / iv(l0)).hi;                           // ln ln t1 − ln ln t0
    }
    if (f2){ fprintf(stderr, "%d blocs (≥ 10^7) sans borne\n", f2); return -1e300; }
    double tv = 0;
    for (long b = 0; b < B; b++){
      Sb = up_(Sb + up_(g[b] * dl[b]));
      if (b) tv = up_(tv + up_(up_(std::fabs(g[b] - g[b - 1])) * rMup(l0s[b])));
    }
    Ab = up_(up_(g[0] * rMup(l0s[0])) + up_(up_(g[B - 1] * rMup(lamz)) + tv));   // sommation d'Abel, reste de Mertens
  }
  double tw = (iv(ldexp(1.0, pw)) / iv(Xd)).hi;
  if (parts){ parts[0] = Vz; parts[1] = Sx; parts[2] = Sb; parts[3] = Ab; }
  return (iv(Vz) - iv(Sx) - iv(Sb) - iv(Ab) - iv(tw)).lo;
}
// ---------- mode 3 : G_z(Q) minoré, z = e^lamz, Q = e^t ----------
static double Gz_cert(double lamz, double t){
  if (t < 0) return 0.0;
  if (t < lamz) return Glow(t);                                   // q ≤ Q < z : G_z(Q) = G(Q)
  double lz1 = ilog(iexp(iv(lamz)) - iv(1.0)).lo, best = Glow(lz1);   // K4 : G_z(Q) ≥ G(e^lz1), e^lz1 ≤ z − 1
  double tp = std::min(t, M_E * lamz), S1, S2; sums_cert(lamz, tp, &S1, &S2);
  return std::max(best, hK2_cert(tp, S1, S2));                    // K2 : Q' = e^tp ∈ [z, Q]
}
static double Gz_d(double lamz, double t){
  if (t < 0) return 0.0;
  if (t < lamz) return Glow_d(t);
  double best = Glow_d(log(exp(lamz) - 1)), tp = std::min(t, M_E * lamz), S1, S2; sums_d(lamz, tp, &S1, &S2);
  return std::max(best, hK2_d(tp, S1, S2));
}
// majorant certifié de Σ_{z ≤ r < y} S(A_r, z)/X (grand crible), blocs [e^μ, e^μ') de raison 1,002 en μ
static double borne_U(I lnX, double lamz, double lamy){
  double lnXm = 0.5 * (lnX.lo + lnX.hi), le[64]; int ne = lneps_list(lnXm, le);
  std::vector<double> m0s; double l = lamz;
  while (l < lamy){ m0s.push_back(l); double l1 = std::min(lamy, l * 1.002); if (l1 - l < 1e-9) l1 = lamy; l = l1; }
  long B = (long)m0s.size(); std::vector<double> g(B); int fails = 0;
  #pragma omp parallel for num_threads(2) schedule(dynamic, 16)
  for (long b = 0; b < B; b++){
    double m1 = b + 1 < B ? m0s[b + 1] : lamy;
    int bk = -1; double bv = 1e300;
    for (int k = 0; k < ne; k++){
      double t = 0.5 * (le[k] + lnXm - m1); if (t < 0) continue;
      double G = Gz_d(lamz, t); if (!(G > 0)) continue;
      double v = (1 + exp(le[k])) / G; if (v < bv){ bv = v; bk = k; }
    }
    double gg = 1e300;
    for (int pass = 0; pass < 2 && gg > 1e299; pass++)
      for (int k = 0; k < ne; k++){
        if (pass == 0 && k != bk) continue;
        double t = ((iv(le[k]) + lnX - iv(m1)) / iv(2.0)).lo;   // Q² ≤ ε X_j/r₁ ≤ ε X/r
        double G = Gz_cert(lamz, t); if (!(G > 0)) continue;
        gg = std::min(gg, ((iv(1.0) + iexp(iv(le[k]))) / iv(G)).hi);
      }
    if (gg > 1e299){
      #pragma omp atomic
      fails++;
    }
    g[b] = gg;
  }
  if (fails) return 1e300;
  double U = 0, tv = 0, gfirst = -1, gprev = 0, glast = 0, lstart = 0;
  for (long b = 0; b < B; b++){
    double m0 = m0s[b], m1 = b + 1 < B ? m0s[b + 1] : lamy;
    if (m1 < LNY.lo){                                             // bloc sous 10^7 : Σ 1/r exacte (ensemble élargi)
      I e0 = iexp(iv(m0)), e1 = iexp(iv(m1)); long a = first_ge(e0.lo), c = first_ge(e1.hi);
      double s = c > a ? (S1p[c] - S1p[a]).hi : 0.0; U = up_(U + up_(g[b] * s));
    } else {
      double mstart = m0;
      if (m0 < LNY.hi){                                           // bloc à cheval : partie exacte jusqu'à 10^7
        I e0 = iexp(iv(m0)); long a = first_ge(e0.lo); double s = (S1p[np] - S1p[a]).hi; U = up_(U + up_(g[b] * s));
        double d = std::max(0.0, ilog(iv(m1) / LNY).hi); U = up_(U + up_(g[b] * d)); mstart = LNY.lo;
      } else U = up_(U + up_(g[b] * ilog(iv(m1) / iv(m0)).hi));
      if (gfirst < 0){ gfirst = g[b]; lstart = mstart; } else tv = up_(tv + up_(up_(std::fabs(g[b] - gprev)) * rMup(mstart)));
      gprev = g[b]; glast = g[b];
    }
  }
  if (gfirst >= 0) U = up_(U + up_(up_(gfirst * rMup(lstart)) + up_(up_(glast * rMup(lamy)) + tv)));
  return U;
}
int main(int argc, char **argv){
  if (argc < 4){ fprintf(stderr, "usage : %s mode LMAX pas [p_départ]\n", argv[0]); return 1; }
  int mode = atoi(argv[1]); double LMAX = atof(argv[2]), step = atof(argv[3]), pstart = argc > 4 ? atof(argv[4]) : 1e18;
  build_tables(true);
  EGd = EG.lo; EMGd = EMG.lo; LNYd = LNY.lo;
  build_cells(C, 1.0002);
  LPc.resize(NA);
  for (int a = 0; a < NA; a++){ alpha_[a] = 1e-3 * std::pow(1.15, a); rankin_cells(C, alpha_[a], LPc[a]); LPY[a] = LPc[a].back(); }
  iw = first_ge(191.0); pw = (int)iw;
  for (long i = iw; i < np; ){ long j = i + 1; while (j < np && (double)pr[j] <= 1.001 * pr[i]) j++; blocks.push_back(Blk{i, j}); i = j; }
  fprintf(stderr, "# %zu cellules de Rankin ; %zu blocs de premiers 191 ≤ ℓ < 10^7 ; π(w) − 3 = %d\n", C.cnt.size(), blocks.size(), pw);
  double hmn, hmx; bool hok = check_H(&hmn, &hmx);
  printf("# contrôle certifié de H (module 30), toute la demi-droite y ≥ 1 : min (H(y) − (4/15) ln y) ≥ %.6f, max ≤ %.6f → %s\n", hmn, hmx, hok ? "(4/15) ln y + 0,48 ≤ H(y) ≤ (4/15) ln y + 1" : "ÉCHEC");
  if (!hok) return 3;
  printf("# V(10^7) ∈ [%.10e, %.10e] ; G(10^7) ≥ %.6f ; e^(−γ) ∈ [%.15f, %.15f]\n", Wp[np].lo, Wp[np].hi, Gf[QT], EMG.lo, EMG.hi);
  double Xd = ((iv(pstart) + iv(1.0)) * iv(2.0) / iv(15.0)).lo;
  printf("# mode %d : grille en ln X de %.4f à ≥ %.0f, pas relatif %.4f ; q ≤ 7,5 X + 1\n", mode, ilog(iv(Xd)).lo, LMAX, step);
  if (mode == 4) printf("#  ln X_j      ln z        V(z)          Σ exacte      Σ blocs       Abel          M = S/X (certifié)   M·ln X\n");
  else printf("#  ln X_j      a      ln z       ln y       V(z)          S/X           ½U/X          ½carrés/X     W/X (certifié)   W/(X·V(z))\n");
  static const double AS[] = {0.17, 0.18, 0.19, 0.20, 0.21, 0.22, 0.23}; const int NAS = 7;
  double minML = 1e9, minR = 1e9; long cnt = 0, bad = 0;
  while (true){
    I lnX = ilog(iv(Xd)); double lnXm = 0.5 * (lnX.lo + lnX.hi);
    double Xn = std::exp(lnXm * (1 + step)); if (!(Xn > Xd)) Xn = up_(Xd);
    double qh = (iv(7.5) * iv(Xn) + iv(1.0)).hi; I lnqh = ilog(iv(qh));   // q ≤ 7,5 X + 1 ≤ q_hi pour X ≤ X_{j+1}
    double W = -1e300, R = 0, parts[4] = {0, 0, 0, 0}; double ba = 0, bz = 0, by = 0, bS = 0, bU = 0, bQ = 0, bV = 0;
    if (mode == 4){
      double lamz = (lnqh * (iv(2.0) / iv(5.0))).hi;            // z = e^lamz ≥ q^(2/5)
      W = borne_S(lnX, Xd, lamz, parts); R = W / parts[0]; bz = lamz; bV = parts[0];
    } else for (int s = 0; s < NAS; s++){
      double lamz = (iv(AS[s]) * lnX).lo;                         // z = e^lamz (≈ X_j^a)
      double lamy = ((iv(2.0) * lnqh - iv(lamz)) / iv(3.0)).hi;   // z·y³ ≥ q_hi²
      if (!(lamy >= (lnqh / iv(2.0)).hi)){ fprintf(stderr, "y² < q_hi\n"); return 3; }
      double pp[4]; double Sx = borne_S(lnX, Xd, lamz, pp);
      double U = borne_U(lnX, lamz, lamy);
      double Sq = (iv(1.0) / (iexp(iv(lamz)) - iv(1.0)) + iv(1.25506) * iexp(iv(lamy) - lnX) / iv(lamy)).hi;   // 1/(z−1) + π(y)/X
      double Wx = (iv(Sx) - iv(U) / iv(2.0) - iv(Sq) / iv(2.0)).lo;
      if (Wx > W){ W = Wx; R = Wx / pp[0]; ba = AS[s]; bz = lamz; by = lamy; bS = Sx; bU = up_(U / 2); bQ = up_(Sq / 2); bV = pp[0]; for (int q = 0; q < 4; q++) parts[q] = pp[q]; }
    }
    cnt++; if (!(W > 0)) bad++;
    if (W * lnX.lo < minML) minML = W * lnX.lo; if (R < minR) minR = R;
    if (cnt % 20 == 1 || !(W > 0)){
      if (mode == 4) printf("%10.4f  %10.4f  %.6e  %.6e  %.6e  %.3e  %+.8e  %+.5f\n", lnX.lo, bz, parts[0], parts[1], parts[2], parts[3], W, W * lnX.lo);
      else printf("%10.4f  %.2f  %9.4f  %9.4f  %.6e  %.6e  %.6e  %.3e  %+.8e  %+.5f\n", lnX.lo, ba, bz, by, bV, bS, bU, bQ, W, R);
      fflush(stdout);
    }
    if (ilog(iv(Xn)).lo >= LMAX) break;
    Xd = Xn;
  }
  printf("# %ld points de grille, %ld échecs ; dernier X_{j+1} ≥ e^%.0f ; min %s·ln X = %.4f ; min %s/(X·V(z)) = %.4f\n", cnt, bad, LMAX,
         mode == 4 ? "M" : "W/X", minML, mode == 4 ? "S" : "W", minR);
  return bad ? 2 : 0;
}
