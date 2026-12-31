/* 12·H(n) pour 0 <= n <= NMAX (nombre de classes de Hurwitz), par les formes réduites (a, b, c),
   b^2 - 4ac = -n, |b| <= a <= c, b >= 0 si |b| = a ou a = c ; poids 1/2 pour a(x^2+y^2), 1/3 pour a(x^2+xy+y^2).
   H(0) = -1/12.  Sortie binaire : int64 [NMAX+1]. */
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
int main(int argc, char **argv){
  ll N = atoll(argv[1]); ll *h = calloc(N + 1, sizeof(ll)); h[0] = -1;
  for (ll a = 1; 3*a*a <= N; a++)
    for (ll b = -a + 1; b <= a; b++){           /* -a < b <= a */
      for (ll c = a; ; c++){
        ll n = 4*a*c - b*b; if (n > N) break;
        if (c == a && b < 0) continue;
        ll w = 12;
        if (b == 0 && c == a) w = 6;             /* a(x^2+y^2) */
        else if (b == a && c == a) w = 4;        /* a(x^2+xy+y^2) */
        h[n] += w;
      }
    }
  fwrite(h, sizeof(ll), N + 1, stdout); return 0;
}
