#include "iv.hpp"
int main(){
  printf("MPFR %s\n", mpfr_get_version());
  I g = C_euler(), l2 = C_log2(), pi = C_pi();
  printf("gamma [%.17g, %.17g]\nln2 [%.17g, %.17g]\npi [%.17g, %.17g]\n", g.lo, g.hi, l2.lo, l2.hi, pi.lo, pi.hi);
  I x = ilog(iv(10.0)); printf("ln 10 [%.17g, %.17g] glibc %.17g\n", x.lo, x.hi, std::log(10.0));
  I e = iexp(-g); printf("e^-γ [%.17g, %.17g] glibc %.17g\n", e.lo, e.hi, std::exp(-0.5772156649015329));
  I s = iv(0.1) + iv(0.2); printf("0.1+0.2 [%.17g, %.17g]\n", s.lo, s.hi);
  I t = iexpm1(iv(1e-10)); printf("expm1(1e-10) [%.17g, %.17g]\n", t.lo, t.hi);
  // vitesse
  double acc = 0; for (int i = 1; i <= 1000000; i++){ I r = ilog(iv((double)i)); acc += r.hi - r.lo; }
  printf("1e6 log : somme des largeurs %.3g\n", acc);
  return 0;
}
