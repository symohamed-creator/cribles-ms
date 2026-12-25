#include <stdio.h>
#include <stdint.h>
int main(){ int pr[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83}; long cnt[100]={0}; long tot=0;
 for(uint64_t n=5;n<(1ULL<<32);n+=2){ int r=0; for(int i=0;i<22;i++){ int p=pr[i]; uint64_t a=n%p; if(a!=0 && (a*a)%p!=1){ r=p; break; } } cnt[r]++; tot++; }
 for(int i=0;i<100;i++) if(cnt[i]) printf("%d %ld %.6e\n",i,cnt[i],(double)cnt[i]/tot); return 0; }
