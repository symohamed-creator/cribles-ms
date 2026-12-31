// iv.hpp — 4.C.61 (certification) : arithmétique d'intervalles en double précision.
//  * opérations de base (+, −, ×, ÷, √) : IEEE 754 arrondi au plus près, puis élargissement d'un ulp de chaque côté
//    (nextafter) ; le résultat exact est à moins d'un demi-ulp du résultat arrondi, donc dans l'intervalle ;
//  * log, exp, log1p, expm1 : MPFR (arrondi correct dirigé, vers le bas pour la borne basse, vers le haut pour la
//    borne haute), à 53 bits, appelée sans en-tête par ses symboles exportés (libmpfr.so.6) ;
//  * constantes γ, ln 2, π : MPFR, arrondies vers l'extérieur.
// Compiler avec -O2 -ffp-contract=off (pas de contraction en FMA), sans -ffast-math.
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
extern "C" {
typedef long mpfr_prec_t; typedef int mpfr_sign_t; typedef long mpfr_exp_t; typedef unsigned long mp_limb_t;
typedef struct { mpfr_prec_t _mpfr_prec; mpfr_sign_t _mpfr_sign; mpfr_exp_t _mpfr_exp; mp_limb_t *_mpfr_d; } __mpfr_struct;
typedef __mpfr_struct mpfr_t[1];
typedef __mpfr_struct *mpfr_ptr; typedef const __mpfr_struct *mpfr_srcptr;
typedef enum { MPFR_RNDN = 0, MPFR_RNDZ, MPFR_RNDU, MPFR_RNDD, MPFR_RNDA, MPFR_RNDF } mpfr_rnd_t;
void mpfr_init2(mpfr_ptr, mpfr_prec_t); void mpfr_clear(mpfr_ptr);
int mpfr_set_d(mpfr_ptr, double, mpfr_rnd_t); double mpfr_get_d(mpfr_srcptr, mpfr_rnd_t);
int mpfr_log(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t); int mpfr_exp(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int mpfr_log1p(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t); int mpfr_expm1(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int mpfr_const_euler(mpfr_ptr, mpfr_rnd_t); int mpfr_const_log2(mpfr_ptr, mpfr_rnd_t); int mpfr_const_pi(mpfr_ptr, mpfr_rnd_t);
const char *mpfr_get_version(void);
}
struct I { double lo, hi; };
static inline double dn_(double x){ return std::nextafter(x, -INFINITY); }
static inline double up_(double x){ return std::nextafter(x, INFINITY); }
static inline I iv(double a){ return I{a, a}; }                    // valeur exacte (double)
static inline I iv(double a, double b){ return I{a, b}; }
static inline I operator+(I a, I b){ return I{dn_(a.lo + b.lo), up_(a.hi + b.hi)}; }
static inline I operator-(I a, I b){ return I{dn_(a.lo - b.hi), up_(a.hi - b.lo)}; }
static inline I operator-(I a){ return I{-a.hi, -a.lo}; }
static inline I operator*(I a, I b){
  double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
  return I{dn_(std::min(std::min(p1, p2), std::min(p3, p4))), up_(std::max(std::max(p1, p2), std::max(p3, p4)))};
}
static inline I operator/(I a, I b){
  if (!(b.lo > 0 || b.hi < 0)){ fprintf(stderr, "iv: division par un intervalle contenant 0 [%g, %g]\n", b.lo, b.hi); abort(); }
  double p1 = a.lo / b.lo, p2 = a.lo / b.hi, p3 = a.hi / b.lo, p4 = a.hi / b.hi;
  return I{dn_(std::min(std::min(p1, p2), std::min(p3, p4))), up_(std::max(std::max(p1, p2), std::max(p3, p4)))};
}
static inline I operator+(I a, double b){ return a + iv(b); }
static inline I operator-(I a, double b){ return a - iv(b); }
static inline I operator*(I a, double b){ return a * iv(b); }
static inline I operator/(I a, double b){ return a / iv(b); }
static inline I operator+(double a, I b){ return iv(a) + b; }
static inline I operator-(double a, I b){ return iv(a) - b; }
static inline I operator*(double a, I b){ return iv(a) * b; }
static inline I operator/(double a, I b){ return iv(a) / b; }
static inline I isqrt(I a){ if (a.lo < 0){ fprintf(stderr, "iv: racine d'un négatif\n"); abort(); } return I{dn_(std::sqrt(a.lo)), up_(std::sqrt(a.hi))}; }
static inline I imin(I a, I b){ return I{std::min(a.lo, b.lo), std::min(a.hi, b.hi)}; }
static inline I imax(I a, I b){ return I{std::max(a.lo, b.lo), std::max(a.hi, b.hi)}; }
static inline I hull(I a, I b){ return I{std::min(a.lo, b.lo), std::max(a.hi, b.hi)}; }
// ---- MPFR ----
struct MPF { mpfr_t a, r; MPF(){ mpfr_init2(a, 53); mpfr_init2(r, 53); } };
static thread_local MPF mpf_;
typedef int (*mpfr_fun)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
static inline double mp_d(mpfr_fun f, double x, mpfr_rnd_t rnd){ mpfr_set_d(mpf_.a, x, MPFR_RNDN); f(mpf_.r, mpf_.a, rnd); return mpfr_get_d(mpf_.r, rnd); }
static inline I ilog(I x){ if (!(x.lo > 0)){ fprintf(stderr, "iv: log d'un intervalle non positif [%g, %g]\n", x.lo, x.hi); abort(); }
  return I{mp_d(mpfr_log, x.lo, MPFR_RNDD), mp_d(mpfr_log, x.hi, MPFR_RNDU)}; }
static inline I iexp(I x){ return I{mp_d(mpfr_exp, x.lo, MPFR_RNDD), mp_d(mpfr_exp, x.hi, MPFR_RNDU)}; }
static inline I ilog1p(I x){ if (!(x.lo > -1)){ fprintf(stderr, "iv: log1p hors domaine\n"); abort(); }
  return I{mp_d(mpfr_log1p, x.lo, MPFR_RNDD), mp_d(mpfr_log1p, x.hi, MPFR_RNDU)}; }
static inline I iexpm1(I x){ return I{mp_d(mpfr_expm1, x.lo, MPFR_RNDD), mp_d(mpfr_expm1, x.hi, MPFR_RNDU)}; }
static inline I ipow(I x, I y){ return iexp(y * ilog(x)); }        // x > 0
static inline I mp_const(int (*c)(mpfr_ptr, mpfr_rnd_t)){
  c(mpf_.r, MPFR_RNDD); double lo = mpfr_get_d(mpf_.r, MPFR_RNDD); c(mpf_.r, MPFR_RNDU); double hi = mpfr_get_d(mpf_.r, MPFR_RNDU); return I{lo, hi}; }
static inline I C_euler(){ return mp_const(mpfr_const_euler); }
static inline I C_log2(){ return mp_const(mpfr_const_log2); }
static inline I C_pi(){ return mp_const(mpfr_const_pi); }
// certitudes
static inline bool lt(I a, I b){ return a.hi < b.lo; }              // a < b certainement
static inline bool le(I a, I b){ return a.hi <= b.lo; }
static inline bool pos(I a){ return a.lo > 0; }
