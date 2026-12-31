// cert30_uniforme.cpp (module 30) — 4.C.69 : borne uniforme pour toutes les marches avec ln X ≥ Λ, colonnes du MS-30 ;
// repris de 4.C.61 : V = (15/4)·Π, G ≥ (4/15) ln Q, q ≤ 7,5 X + 1, crible par les premiers ≥ 7.
// P₄ (mode 4, comme p4_uniforme.c) ou P₃ par poids de Kuhn (mode 3, comme p3_uniforme.c), en intervalles.
//
// Chaque morceau est une fonction monotone de X (voir les en-têtes de p4_uniforme.c et p3_uniforme.c) ; on l'évalue en
// X = e^Λ, du côté utile, en arithmétique d'intervalles. Différences avec les programmes en double :
//  * q ≤ 1,5 X + 1 (au lieu du lemme de Dusart sur les intervalles) : ln z = 0,4·ln(1,5 X + 1) en mode 4 ;
//  * LP_Y(α) = Σ_{5≤p<10^7} ln(1 + (p^α − 1)/p) majoré par cellules (n_j · ln(1 + (pmax_j^α − 1)/pmin_j)) ;
//  * B_II : la queue j ≥ J est majorée explicitement (2 × le terme j = J pris avec β = 0,25·1,04^31 ≈ 0,84 : le rapport de deux termes
//    successifs est ≤ 2 e^(−6,25 β)/(1 − δ) < 1/2, car v_{j+1} − v_j = 1/(4 u_j) ≥ 1/(4 u_min) ≥ 6,25) ;
//  * ε, la minoration de κ et β sont choisis en double ; seule la borne choisie est évaluée en intervalles.
//   ./cert_uniforme mode Λ umin [a]
// Compilation : g++ -O2 -ffp-contract=off -o cert30_uniforme cert30_uniforme.cpp libmpfr.so.6 libgmp.so.10
#include "tables30.hpp"
static const int NAF = 430, NBE = 120;
static double af[NAF], LPYu[NAF], BkPref[NAF], be_g[NBE]; static I Ein_g[NBE];
static double EGd, EMGd, LNYd;
static double rM_d(double L){ return 0.1 / (L * L) + 4.0 / (15 * L * L * L); }
static double rE_d(double L){ return 0.2 / L + 0.2 / (L * L); }
static double Bk_sup(double amax){                               // sup_{0<α≤amax} [LP_Y(α) − Ein(α ln Y)], majoré
  if (amax <= af[0]) return LPYu[0];
  if (amax >= af[NAF - 1]) return 1e300;
  int a = 0, b = NAF - 1; while (b - a > 1){ int m = (a + b) / 2; if (af[m] <= amax) a = m; else b = m; }
  return BkPref[a];
}
static double Bk_sup_d(double amax){ return Bk_sup(amax); }
// br(v) = v(2 − ln v) − 1 − 2v rM(L) − (2 rE(L) + 3,75 ln v + 7,5 rM(L))/L : minorant certifié de G_ℓ(ℓ^v)/((4/15) ln ℓ)
// (inclusion–exclusion K2 avec (4/15) ln y + 0,48 ≤ H(y) ≤ (4/15) ln y + 1, Mertens explicite ; v double exact ≥ 1)
static double br_cert(double vp, I L){
  I v = iv(vp), lv = ilog(v); I rm = iv(rMup(L.lo)), re = iv(rEup(L.lo));
  I num = iv(2.0) * re + iv(3.75) * lv + iv(7.5) * rm;           // ≥ 0
  return (v * (iv(2.0) - lv) - iv(1.0) - iv(2.0) * v * rm - num / L).lo;
}
static double br_d(double vp, double L){ return vp * (2 - log(vp)) - 1 - 2 * vp * rM_d(L) - (2 * rE_d(L) + 3.75 * log(vp) + 7.5 * rM_d(L)) / L; }
int main(int argc, char **argv){
  if (argc < 4){ fprintf(stderr, "usage : %s mode Λ umin [a]\n", argv[0]); return 1; }
  int mode = atoi(argv[1]); double Lam = atof(argv[2]), umin = atof(argv[3]), aa = argc > 4 ? atof(argv[4]) : 0.21;
  build_tables(true); EGd = EG.lo; EMGd = EMG.lo; LNYd = LNY.lo;
  long iw = first_ge(191.0); int pw = (int)iw; I Vw = Wp[iw], VY = Wp[np];
  // LP_Y(α) sur la grille af, par cellules de raison 1,002
  Cells C; build_cells(C, 1.002); std::vector<double> LP;
  for (int a = 0; a < NAF; a++){ af[a] = 1e-5 * std::pow(1.03, a); rankin_cells(C, af[a], LP); LPYu[a] = LP.back(); }
  double run = LPYu[0];
  for (int a = 0; a + 1 < NAF; a++){
    double ub = (iv(LPYu[a + 1]) - iv(Ein_lo((iv(af[a]) * LNY).lo))).hi; if (ub > run) run = ub; BkPref[a] = run;
  }
  BkPref[NAF - 1] = 1e300;
  for (int k = 0; k < NBE; k++){ be_g[k] = 0.25 * std::pow(1.04, k); Ein_g[k] = Ein_pt(be_g[k]); }
  I L3 = iv(15.0) / iv(4.0) * EMG;                               // (15/4) e^(−γ)
  I LamI = iv(Lam);
  // ---------- A ----------
  double utop, Ahi_lnz; double A;
  if (mode == 4){
    I lnq = LamI + ilog(iv(7.5)) + ilog1p(iv(1.0) / (iv(7.5) * iexp(LamI))); // ln(7,5 X + 1), X = e^Λ
    double lnz = (lnq * (iv(2.0) / iv(5.0))).hi; Ahi_lnz = lnz;
    I L = iv(lnz); A = (L3 * (iv(1.0) - iv(0.2) / (L * L)) * LamI / L).lo;
    utop = (iv(lnz) / LamI).hi;                                   // u_z(X) = ln z/ln X décroît en X
  } else {
    I L = iv(aa) * LamI; Ahi_lnz = L.hi;
    A = (L3 * (iv(1.0) - iv(0.2) / (L * L)) / iv(aa)).lo;
    utop = aa;
  }
  // ---------- B_I : w ≤ ℓ < 10^7, ε = X^(−1/2), Rankin avec le produit jusqu'à 10^7 ----------
  double BI = 1e300, aBI = 0;
  for (int a = 0; a < NAF; a++){
    double al = af[a]; if (!((iv(al) * LamI).lo > 4.05)) continue;
    double d = iexp(-(iv(al) * (LamI / iv(4.0) - LNY / iv(2.0))) + iv(LPYu[a])).hi; if (!(d < 0.5)) continue;
    double b = (LamI * (Vw - VY) * (iexp(-LamI / iv(2.0)) + iv(d)) / (iv(1.0) - iv(d))).hi;
    if (b < BI){ BI = b; aBI = al; }
  }
  // ---------- B_II : 10^7 ≤ ℓ < X^umin, blocs dyadiques en u ----------
  double rmY = rMup(LNY.lo);
  I fac2 = (iv(1.0) + iv(0.2) / (LNY * LNY)) * (iv(1.0) + iv(1.0) / iv((double)(Y - 1))) * (iv(1.0) + iv(4.0) * iv(rmY));
  double BII = 0, maxbest = 0; const int J = 60;
  for (int j = 0; j <= J; j++){
    double uj = umin * ldexp(1.0, -j);
    I vj = (iv(0.25) - iv(uj) / iv(2.0)) / iv(uj);
    double den = std::max((iv(uj) * LamI).lo, LNY.lo);            // minorant de max(u_j ln X, ln Y)
    double best = 1;
    for (int k = 0; k < NBE; k++){
      if (j == J && k != 31) continue;                            // j = J : β = 0,25·1,04^31 ≈ 0,84, pour la queue
      double be = be_g[k];
      double bk = Bk_sup((iv(be) / iv(den)).hi); if (bk > 1e299) continue;
      double ex = (-(iv(be) * vj) + Ein_g[k] + iv(bk) + iv(2.0) * iexpm1(iv(be)) * iv(rmY)).hi;
      double d = iexp(iv(ex)).hi; if (d < best) best = d;
    }
    if (!(best < 0.5)){ printf("# B_II : bloc j = %d sans borne utile (%.3f)\n", j, best); return 1; }
    double term = (L3 * fac2 / iv(uj) * iv(best) / (iv(1.0) - iv(best))).hi;
    if (j < J){ if (best > maxbest) maxbest = best; BII = up_(BII + term); }
    else BII = up_(BII + up_(2 * term));                          // queue j ≥ J ≤ 2 × terme(J)
    if (j == J && best > maxbest){ printf("# B_II : δ_J > max δ_j\n"); return 1; }
  }
  double BIIx = (L3 * fac2 * iv(2.0) * LamI / LNY * iexp(-LamI / iv(2.0)) / (iv(1.0) - iv(maxbest))).hi;
  // ---------- B_III : X^umin ≤ ℓ < z, blocs fixes en u (raison 1,002) ----------
  double lnt0min = (iv(umin) * LamI).lo;
  I lt0 = iv(lnt0min);
  double eta3 = (iv(0.2) / (lt0 * lt0) + (iv(1.0) + iv(0.2) / (lt0 * lt0)) / iexpm1(lt0)).hi;
  double S3 = 0, tv = 0, efirst = -1, elast = 0, eprev = 0, K[3] = {0, 0, 0}; long nblk = 0;
  for (double u0 = umin; u0 < utop; ){
    double u1 = std::min(utop, u0 * 1.002);
    double lnt0 = u0 * Lam, lnt1 = u1 * Lam;
    // présélection (double)
    double bestd = 1e300, bcc = -1; int bh = -1, bk = -1;
    for (double cc = 0.0005; cc <= 0.6; cc *= 1.06){
      double lnQfac = (1 - cc - u1) / 2; if (lnQfac <= 0) continue;
      double v0 = lnQfac / u0, v1 = lnQfac / u1, fV = 1 - 0.2 / (lnt1 * lnt1), ope = 1 + exp(-cc * Lam);
      auto consider = [&](double kap, int h, int k){ if (!(kap > 0)) return; if (kap > 1) kap = 1; double e = ope / kap - 1; if (e < bestd){ bestd = e; bcc = cc; bh = h; bk = k; } };
      if (v0 < 1){ consider(EMGd * fV * v1, 0, -1); continue; }
      double vp = std::min(v0, M_E);
      consider(EMGd * fV * (u0 / u1) * br_d(vp, lnt0), 1, -1);
      for (int k = 0; k < NBE; k++){
        double ex = -be_g[k] * v1 + Ein_g[k].hi + Bk_sup_d(be_g[k] / lnt1) + 2 * expm1(be_g[k]) * rM_d(LNYd);
        if (ex >= 0) continue; consider(-expm1(ex), 2, k);
      }
    }
    if (bh < 0){ printf("# bloc u = %.4f sans borne\n", u0); return 1; }
    // évaluation certifiée
    I U0 = iv(u0), U1 = iv(u1), Lt0 = U0 * LamI, Lt1 = U1 * LamI;
    I lnQfac = (iv(1.0) - iv(bcc) - U1) / iv(2.0), v0 = lnQfac / U0, v1 = lnQfac / U1;
    double fV = (iv(1.0) - iv(0.2) / (Lt1 * Lt1)).lo, kap = -1;
    if (bh == 0){ if (!(v0.hi < 1)) { printf("# K1' ambigu\n"); return 1; } kap = (EMG * iv(fV) * iv(v1.lo)).lo; }
    else {
      if (!(v0.lo >= 1)){ printf("# K2'/K3' ambigu\n"); return 1; }
      if (bh == 1){ double vp = std::min(v0.lo, M_E); kap = (EMG * iv(fV) * (U0 / U1) * iv(br_cert(vp, Lt0))).lo; }
      else {
        double be = be_g[bk], bks = Bk_sup((iv(be) / Lt1).hi);
        double ex = (-(iv(be) * iv(v1.lo)) + Ein_g[bk] + iv(bks) + iv(2.0) * iexpm1(iv(be)) * iv(rmY)).hi;
        if (!(ex < 0)){ printf("# K3' non négatif\n"); return 1; }
        kap = (iv(1.0) - iexp(iv(ex))).lo;
      }
    }
    if (!(kap > 0)){ printf("# κ ≤ 0 (bloc u = %.4f)\n", u0); return 1; }
    if (kap > 1) kap = 1;
    double e = ((iv(1.0) + iexp(-(iv(bcc) * LamI))) / iv(kap) - iv(1.0)).hi; if (e < 0) e = 0;
    double w = (iv(1.0) / U0 - iv(1.0) / U1).hi;
    S3 = up_(S3 + up_(e * w)); K[bh] = up_(K[bh] + up_(e * w));
    if (efirst < 0) efirst = e; else tv = up_(tv + (iv(up_(std::fabs(e - eprev))) / U0).hi);
    eprev = e; elast = e; nblk++;
    u0 = u1;
  }
  double BIII = (L3 * iv(S3)).hi;
  double AbIII = (L3 * iv(eta3) * (iv(efirst) / iv(umin) + iv(elast) / iv(utop) + iv(tv))).hi;
  double Bw = (LamI * iv(ldexp(1.0, pw)) * iexp(-LamI)).hi;
  double Spart = (iv(A) - iv(BI) - iv(BII) - iv(BIIx) - iv(BIII) - iv(AbIII) - iv(Bw)).lo;
  printf("Λ = %.0f (X ≥ e^Λ), mode %d, umin = %.3f, w = 191 : ln z(Λ) ≤ %.6f, u_top = %.6f, %ld blocs en u ; q ≤ 7,5 X + 1\n", Lam, mode, umin, Ahi_lnz, utop, nblk);
  printf("  A      ≥ %.8f   (ln X · V(z))\n", A);
  printf("  B_I    ≤ %.4e   (premiers 191 ≤ ℓ < 10^7, α = %.5f)\n", BI, aBI);
  printf("  B_II   ≤ %.4e + %.4e   (10^7 ≤ ℓ < X^umin ; pire δ_j = %.3e)\n", BII, BIIx, maxbest);
  printf("  B_III  ≤ %.8f   (K1' %.4f, K2' %.4f, K3' %.4f) ; Abel ≤ %.4e (η ≤ %.3e)\n", BIII, (L3 * iv(K[0])).hi, (L3 * iv(K[1])).hi, (L3 * iv(K[2])).hi, AbIII, eta3);
  printf("  2^(π(w)−3)·ln X/X ≤ %.3e\n", Bw);
  printf("  partie S : ln X · S(A,z)/X ≥ %.8f   (S/(X·V(z)) ≥ %.4f)\n", Spart, Spart / A);
  if (mode == 4){
    printf("  ln X · S(A,z)/X ≥ %.8f pour tout X ≥ e^%.0f → %s\n", Spart, Lam, Spart > 0 ? "positif (certifié)" : "ÉCHEC");
    return Spart > 0 ? 0 : 2;
  }
  // ---------- mode 3 : partie U et carrés ----------
  double uy = ((iv(2.0) - iv(aa)) / iv(3.0) + (iv(2.0) * ilog(iv(7.5)) + iv(1e-6)) / (iv(3.0) * LamI)).hi;   // 2/(7,5X) ≤ 10^(−6)
  I L0 = iv(aa) * LamI;
  double Uk = 0, gfirst = -1, glast = 0, gprev = 0, tvU = 0; long nbU = 0;
  for (double u0 = aa; u0 < uy; ){
    double u1 = std::min(uy, u0 * 1.002);
    double bestd = 1e300, bcc = -1;
    for (double cc = 0.0005; cc <= 0.6; cc *= 1.06){
      double v = (1 - cc - u1) / (2 * aa); if (v <= 0) continue;
      double g = v < 1 ? v : br_d(std::min(v, M_E), aa * Lam); if (!(g > 0)) continue;
      double e = 0.5 * (1 + exp(-cc * Lam)) * 3.75 / (aa * g); if (e < bestd){ bestd = e; bcc = cc; }
    }
    if (bcc < 0){ printf("# U : bloc u = %.4f sans borne\n", u0); return 1; }
    I v = (iv(1.0) - iv(bcc) - iv(u1)) / (iv(2.0) * iv(aa)); double g;
    if (v.hi < 1) g = v.lo;                                        // (K1) Q_min < z : G_z(Q) ≥ (4/15) ln Q ≥ (4/15)(a ln X) v
    else if (v.lo >= 1) g = br_cert(std::min(v.lo, M_E), L0);      // (K2) Q' = z^vp
    else { printf("# U : v ambigu\n"); return 1; }
    if (!(g > 0)){ printf("# U : g ≤ 0\n"); return 1; }
    double e = (iv(0.5) * (iv(1.0) + iexp(-(iv(bcc) * LamI))) * iv(3.75) / (iv(aa) * iv(g))).hi;
    Uk = up_(Uk + up_(e * ilog(iv(u1) / iv(u0)).hi));
    if (gfirst < 0) gfirst = e; else tvU = up_(tvU + up_(std::fabs(e - gprev)));
    gprev = e; glast = e; nbU++;
    u0 = u1;
  }
  double AbU = (iv(up_(gfirst + up_(glast + tvU))) * iv(rMup(L0.lo))).hi;
  double Upart = up_(Uk + AbU);
  double Sqpart = (iv(0.5) * (LamI / iexpm1(iv(aa) * LamI) + iv(1.25506) * iexp((iv(uy) - iv(1.0)) * LamI) / iv(aa))).hi;
  double tot = (iv(Spart) - iv(Upart) - iv(Sqpart)).lo;
  printf("  partie U : (ln X/2) · Σ S(A_r,z)/X ≤ %.8f   (dont Abel %.3e ; %ld blocs, u_y ≤ %.6f) ; carrés ≤ %.3e\n", Upart, AbU, nbU, uy, Sqpart);
  printf("  ln X · W/X ≥ %.8f (W/(X·V(z)) ≥ %.4f) pour tout X ≥ e^%.0f → %s\n", tot, tot / A, Lam, tot > 0 ? "positif (certifié)" : "ÉCHEC");
  return tot > 0 ? 0 : 2;
}
