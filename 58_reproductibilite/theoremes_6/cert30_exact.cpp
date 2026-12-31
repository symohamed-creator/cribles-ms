// cert30_exact.cpp (module 30) — 4.C.69 : un P₃ par poids de Kuhn (mode 3) dans chaque colonne du MS-30 de chaque marche
// p → q, pour p_début ≤ p < p_fin, en arithmétique d'intervalles (iv.hpp). Repris de 4.C.61 : crible par les premiers ≥ 7,
// X = (q² − p²)/30 ≥ (2/15)(p + 1), G(Q) sur les q premiers à 30, θ plus petits.
//
// Mêmes bornes que p4_exact.c (mode 4) et p3_exact.c (mode 3) ; ce qui change :
//  * toute quantité réelle est un intervalle qui contient sa valeur exacte, et l'on ne garde que le côté utile ;
//  * G(Q) = Σ_{q ≤ Q, (q,30)=1} μ²(q)/φ(q) : table sommée avec arrondi vers le bas (chaque terme et chaque somme) ;
//  * G_ℓ(Q) (arbre de Fenwick, sommes arrondies au plus près) : multiplié par 1 − 2^(−20). Une somme de n termes positifs,
//    calculée dans n'importe quel ordre, a une erreur relative ≤ γ_h = h·u/(1 − h·u), où h est le nombre d'additions que
//    traverse un terme (Higham, Accuracy and Stability of Numerical Algorithms, 2e éd., § 4.2) ; ici h ≤ 6·10^7 + 27 < 2^26,
//    u = 2^(−53), plus u pour l'arrondi de chaque 1/φ(q) : erreur relative < 2^(−25) ;
//  * le grand crible est appliqué avec un Q réel quelconque ≥ 1 : (N − 1 + Q²)/L(Q), L(Q) = G(⌊Q⌋), N ≤ X/d + 1 ;
//  * mode 3 : z est un double fixé ; y est un double tel que z·y³ ≥ q_hi² et y² ≥ q_hi soient vérifiés en intervalles.
//   ./cert_exact mode p_début p_fin raison wmax gmax
// Compilation : g++ -O2 -ffp-contract=off -o cert30_exact cert30_exact.cpp libmpfr.so.6 libgmp.so.10
#include "iv.hpp"
#include <vector>
#include <cstdint>
#include <cstring>
#define R0 20000000L
struct Item { uint32_t pmax, q; double inv; };
static std::vector<double> fen; static long fsz;
static void fwadd(long i, double v){ for (; i <= fsz; i += i & -i) fen[i] += v; }
static double fpre(long i){ double s = 0; if (i > fsz) i = fsz; for (; i > 0; i -= i & -i) s += fen[i]; return s; }
static const double KF = 1.0 - 1.0 / 1048576.0;                 // 1 − 2^(−20), exact
static const double EPS[] = {0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0}; static const int NE = 10;
static const double TH[] = {0.06, 0.07, 0.08, 0.09, 0.095, 0.105, 0.115, 0.125, 0.135, 0.145, 0.16}; static const int NT = 11;
static double rMup(double x){ I L = ilog(iv(x)); L = iv(L.lo); return (iv(0.1) / (L * L) + (iv(4.0) / iv(15.0)) / (L * L * L)).hi; }
int main(int argc, char **argv){
  if (argc < 7){ fprintf(stderr, "usage : %s mode p_début p_fin raison wmax gmax\n", argv[0]); return 1; }
  int mode = atoi(argv[1]); double pa = atof(argv[2]), pb = atof(argv[3]), ratio = atof(argv[4]); int wmax = atoi(argv[5]); double gmax = atof(argv[6]);
  double Xmax = (2.0 / 15.0) * (pb + 1);
  long Qmax = mode == 4 ? (long)std::sqrt(Xmax / wmax) + 2 : (long)std::sqrt(Xmax / 5) + 2;
  if (Qmax > 60000000L) Qmax = 60000000L;                       // au-delà, G pris en Q tronqué : borne valide, plus faible
  double zmax = mode == 4 ? std::pow((pb * ratio + gmax) * (pb * ratio + gmax), 0.2) : std::pow((pb * ratio + gmax) * (pb * ratio + gmax), 0.17);
  long Smax = std::max(Qmax, 2 * (long)zmax + 100); if (mode == 3) Smax = std::max(Smax, R0);   // Bertrand : un premier entre z et 2z
  std::vector<uint32_t> spf(Smax + 1, 0);
  for (long i = 2; i <= Smax; i++) if (!spf[i]) for (long j = i; j <= Smax; j += i) if (!spf[j]) spf[j] = (uint32_t)i;
  std::vector<uint32_t> pr; for (long i = 7; i <= Smax; i++) if (spf[i] == i) pr.push_back((uint32_t)i);
  long np = (long)pr.size();
  // G(Q) minoré (arrondis vers le bas) et éléments (P+(q), q, 1/φ(q)) pour l'arbre de Fenwick
  std::vector<double> Gf(Qmax + 1, 0.0); std::vector<Item> it; it.reserve(Qmax / 3 + 10);
  { double s = 0;
    for (long n = 1; n <= Qmax; n++){
      if (n % 2 && n % 3 && n % 5){
        long m = n; double phi = 1; uint32_t pm = 1; bool ok = true;
        while (m > 1){ uint32_t f = spf[m]; m /= f; if (m % f == 0){ ok = false; break; } phi *= (double)(f - 1); pm = f; }
        if (ok){ it.push_back(Item{pm, (uint32_t)n, 1.0 / phi}); s = dn_(s + dn_(1.0 / phi)); }
      }
      Gf[n] = s;
    } }
  std::sort(it.begin(), it.end(), [](const Item &a, const Item &b){ return a.pmax < b.pmax || (a.pmax == b.pmax && a.q < b.q); });
  long ni = (long)it.size();
  // mode 3 : Σ 1/r et Σ 1/r² sur les premiers 7 ≤ r < R0 (intervalles)
  std::vector<I> SR1, SR2; long npR = 0;
  if (mode == 3){
    SR1.push_back(iv(0.0)); SR2.push_back(iv(0.0));
    for (long i = 0; i < np && pr[i] < R0; i++){ I p = iv((double)pr[i]); I a = iv(1.0) / p; SR1.push_back(SR1.back() + a); SR2.push_back(SR2.back() + a / p); npR = i + 1; }
  }
  auto first_ge = [&](double x, long hi){ long a = 0, b = hi; while (a < b){ long m = (a + b) / 2; if ((double)pr[m] < x) a = m + 1; else b = m; } return a; };
  fen.assign(Qmax + 2, 0.0);
  if (mode == 4) printf("# p_lo        p_hi        X_lo         z_hi        L(X_lo) certifié   X·V(z)       L/(X·V(z))   pente c       π(w)−2\n");
  else printf("# p_lo        p_hi        X_lo        θ      z            y            W(X_lo) certifié  X·V(z)      W/(X·V(z))  S/XV    ½U/XV   pente\n");
  double minratio = 1e9, minc = 1e9; long nint = 0, nbad = 0;
  for (double plo = pa; plo < pb; plo *= ratio){
    double phi_ = plo * ratio; if (phi_ > pb) phi_ = pb;
    double Xlo = ((iv(plo) + iv(1.0)) * iv(2.0) / iv(15.0)).lo;  // X ≥ (2/15)(p + 1) ≥ X_lo
    double qhi = (iv(phi_) + iv(gmax)).hi;                       // q ≤ p + gmax < p_{i+1} + gmax
    I lnq = ilog(iv(qhi));
    fsz = mode == 4 ? (long)std::sqrt(EPS[NE - 1] * Xlo / wmax) + 2 : (long)std::sqrt(Xlo / 5) + 2; if (fsz > Qmax) fsz = Qmax;
    std::fill(fen.begin(), fen.begin() + fsz + 2, 0.0);
    // niveaux de crible
    double zt[NT], yt[NT]; int ntz = mode == 4 ? 1 : NT;
    if (mode == 4){ zt[0] = iexp(lnq * (iv(2.0) / iv(5.0))).hi; }  // z ≥ q^(2/5)
    else for (int t = 0; t < NT; t++){
      double z = iexp(lnq * iv(2.0 * TH[t])).hi;                 // un double fixé (la valeur de θ n'importe pas)
      double y = iexp((iv(2.0) * lnq - ilog(iv(z))) / iv(3.0)).hi;
      for (int k = 0; k < 64 && !((iv(z) * iv(y) * iv(y) * iv(y)).lo >= (iv(qhi) * iv(qhi)).hi && (iv(y) * iv(y)).lo >= qhi); k++) y = up_(y);
      if (!((iv(z) * iv(y) * iv(y) * iv(y)).lo >= (iv(qhi) * iv(qhi)).hi && (iv(y) * iv(y)).lo >= qhi)){ fprintf(stderr, "y non certifié\n"); return 3; }
      zt[t] = z; yt[t] = y;
    }
    long k = 0; double Ssl_lo = 0, Ssl_hi = 0, Sc_lo = 0, Sc_hi = 0; I Vrun = iv(1.0); int cnt = 0, tnext = 0;
    struct WC { double sl_lo, c_lo; I V; int pw; } wc[64]; int nwv = 0;
    double bestW = -1e300, bestXV = 1, bestS = 0, bestU = 0, bestc = 0, bestWabs = 0; int bestt = -1, bestpw = 0;
    for (long j = 0; j < np; j++){
      uint32_t l = pr[j];
      while (k < ni && it[k].pmax < l){ if (it[k].q <= (uint32_t)fsz) fwadd((long)it[k].q, it[k].inv); k++; }   // q de P+(q) < ℓ
      // ---- évaluation(s) : l'état contient exactement les premiers < z (et les q de P+ < z) ----
      while (tnext < ntz && (double)l >= zt[tnext]){
        double z = zt[tnext];
        // partie S : meilleur w
        double cU = 0, Uc = 0, cSq = 0, Sq0 = 0;
        if (mode == 3){
          double y = yt[tnext];
          double gfs = -1, gfc = 0, gps = 0, gpc = 0, gls = 0, glc = 0, tvs = 0, tvc = 0, rstart = 0; bool beyond = false;
          for (double r0 = z; r0 < y; r0 *= 1.01){
            double r1 = std::min(r0 * 1.01, y);
            // choix de ε (double), puis évaluation certifiée
            int order[NE]; double val[NE];
            for (int e = 0; e < NE; e++){
              order[e] = e; double Qd = std::sqrt(EPS[e] * Xlo / r1); val[e] = 1e300; if (Qd < 1) continue;
              long Qi = (long)Qd; double G = (double)Qi < z ? Gf[std::min(Qi, Qmax)] : fpre(Qi);
              if (G > 0) val[e] = (1 + EPS[e]) / G;
            }
            std::sort(order, order + NE, [&](int a, int b){ return val[a] < val[b]; });
            double gs = -1, gc = 0;
            for (int oo = 0; oo < NE && gs < 0; oo++){
              int e = order[oo]; if (val[e] > 1e299) break;
              long Qs = (long)std::floor(isqrt(iv(EPS[e]) * iv(Xlo) / iv(r1)).lo);   // Qs ≤ ⌊Q⌋, Q² = ε X_lo/r₁ ≤ ε X/r
              if (Qs < 1) continue;
              double Glo = (double)Qs < z ? Gf[std::min(Qs, Qmax)] : dn_(fpre(Qs) * KF);
              if (!(Glo > 0)) continue;
              gs = (iv(1.0) / iv(Glo)).hi; gc = (iv(EPS[e]) / iv(Glo)).hi;
            }
            if (gs < 0){ fprintf(stderr, "bloc U sans borne\n"); return 3; }
            if (r1 <= (double)R0){
              long i0 = first_ge(r0, npR), i1 = first_ge(r1, npR);
              double s1 = (SR1[i1] - SR1[i0]).hi; if (s1 < 0) s1 = 0;
              cU = up_(cU + up_(gs * s1)); Uc = up_(Uc + up_(gc * s1));
            } else {
              if (!beyond){ beyond = true; rstart = r0; }
              double dl = (ilog(ilog(iv(r1))) - ilog(ilog(iv(r0)))).hi;
              cU = up_(cU + up_(gs * dl)); Uc = up_(Uc + up_(gc * dl));
              if (gfs < 0){ gfs = gs; gfc = gc; } else { double rm = rMup(r0); tvs = up_(tvs + up_(up_(std::fabs(gs - gps)) * rm)); tvc = up_(tvc + up_(up_(std::fabs(gc - gpc)) * rm)); }
              gps = gs; gpc = gc; gls = gs; glc = gc;
            }
          }
          if (beyond){
            double ra = rMup(rstart), rb = rMup(y);
            cU = up_(cU + up_(up_(gfs * ra) + up_(up_(gls * rb) + tvs)));
            Uc = up_(Uc + up_(up_(gfc * ra) + up_(up_(glc * rb) + tvc)));
          }
          long iz = first_ge(z, npR);
          cSq = up_((SR2[npR] - SR2[iz]).hi + (iv(1.0) / iv((double)(R0 - 1))).hi);
          Sq0 = (iv(1.25506) * iv(y) / ilog(iv(y))).hi;
        }
        for (int a = 0; a < nwv; a++){
          double dsl = up_(Ssl_hi - wc[a].sl_lo), dc = up_(Sc_hi - wc[a].c_lo);
          double cL = (wc[a].V - iv(dsl)).lo;                     // pente de la borne de S(A,z)
          double c = (iv(cL) - iv(cU) / iv(2.0) - iv(cSq) / iv(2.0)).lo;
          double D = (iv(ldexp(1.0, wc[a].pw)) + iv(dc) + iv(Uc) * iv(Xlo) / iv(2.0) + iv(Sq0) / iv(2.0)).hi;
          double W = (iv(Xlo) * iv(c) - iv(D)).lo;
          double XV = (iv(Xlo) * Vrun).hi, r = W / XV;
          if (c > 0 && r > bestW){
            bestW = r; bestXV = XV; bestWabs = W; bestc = c; bestt = tnext; bestpw = wc[a].pw;
            bestS = (iv(Xlo) * iv(cL) - iv(ldexp(1.0, wc[a].pw)) - iv(dc)).lo / XV;
            bestU = (iv(cU) * iv(Xlo) + iv(Uc) * iv(Xlo)).hi / 2 / XV;
          }
        }
        tnext++;
      }
      if (tnext >= ntz) break;
      if (l <= (uint32_t)wmax && nwv < 64){ wc[nwv] = WC{Ssl_lo, Sc_lo, Vrun, cnt}; nwv++; }
      Vrun = Vrun * (iv(1.0) - iv(1.0) / iv((double)l)); cnt++;
      // T_ℓ ≤ (X/ℓ + Q²)/G_ℓ(Q) : choix de Q (double), puis majorants certifiés de la pente 1/(ℓ G) et de la constante Q²/G
      double best = 1e300; long bQ = -1;
      for (int e = 0; e < NE; e++){
        double Qd = std::sqrt(EPS[e] * Xlo / l); if (Qd < 1) continue;
        long Qi = (long)Qd; double G = Qi < (long)l ? Gf[std::min(Qi, Qmax)] : fpre(Qi);
        if (!(G > 0)) continue;
        double t = (Xlo / l + (double)Qi * Qi) / G; if (t < best){ best = t; bQ = Qi; }
      }
      double tsl = (iv(1.0) / iv((double)l)).hi, tc = 1.0;       // borne triviale |A_ℓ| ≤ X/ℓ + 1
      if (bQ >= 1){
        double Glo = bQ < (long)l ? Gf[std::min(bQ, Qmax)] : dn_(fpre(bQ) * KF);
        if (Glo > 0){
          double s1 = (iv(1.0) / (iv((double)l) * iv(Glo))).hi, c1 = (iv((double)bQ) * iv((double)bQ) / iv(Glo)).hi;
          if (up_(s1 * Xlo + c1) < up_(tsl * Xlo + tc)){ tsl = s1; tc = c1; }
        }
      }
      Ssl_lo = dn_(Ssl_lo + tsl); Ssl_hi = up_(Ssl_hi + tsl); Sc_lo = dn_(Sc_lo + tc); Sc_hi = up_(Sc_hi + tc);
    }
    nint++;
    if (bestt < 0 || bestWabs <= 0 || bestc <= 0){
      nbad++; printf("%.4e  %.4e  %.4e  ÉCHEC\n", plo, phi_, Xlo); fflush(stdout); continue;
    }
    if (bestW < minratio) minratio = bestW; if (bestc < minc) minc = bestc;
    if (mode == 4) printf("%.4e  %.4e  %.4e  %10.1f  %+.6e   %.4e  %+8.4f   %+.4e   %d\n", plo, phi_, Xlo, zt[0], bestWabs, bestXV, bestW, bestc, bestpw);
    else printf("%.4e  %.4e  %.4e  %.3f  %11.1f  %.4e  %+.6e   %.4e  %+.4f  %.4f  %.4f  %+.3e\n", plo, phi_, Xlo, TH[bestt], zt[bestt], yt[bestt],
                bestWabs, bestXV, bestW, bestS, bestU, bestc);
    fflush(stdout);
  }
  printf("# %ld intervalles, %ld échecs ; min %s/(X·V(z)) certifié = %.4f ; min pente certifiée = %.4e\n", nint, nbad, mode == 4 ? "L" : "W", minratio, minc);
  return nbad ? 2 : 0;
}
