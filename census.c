// Exact census of equal-gap runs among consecutive primes <= X (Erdos #141).
// Segmented odd-only sieve with presieve pattern for p=3,5,7,11,13;
// streaming detection of maximal equal-gap blocks and CPAP-k windows.
// A CPAP-k window is k consecutive primes in arithmetic progression,
// equivalently k-1 equal adjacent prime gaps.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
static uint64_t pi_=0, prev=0, prevgap=0; static int run=1;
static uint64_t windows[64]={0}, maximal[64]={0}, best=0;
static uint64_t hash=1469598103934665603ULL;
static uint64_t checkpoints[20]; static int ncp=0, cpi=0;
static uint64_t first_start[64]={0};
static void emit_prime(uint64_t q){
  while(cpi<ncp && q>checkpoints[cpi]){ printf("CHECKPOINT %llu pi=%llu\n",(unsigned long long)checkpoints[cpi],(unsigned long long)pi_); cpi++; }
  pi_++;
  if(prev==0){ prev=q; return; }
  uint64_t gap=q-prev;
  hash^=(gap&0xff); hash*=1099511628211ULL; hash^=((gap>>8)&0xff); hash*=1099511628211ULL;
  if(gap==prevgap){ run++; }
  else { if(run>=3) maximal[run]++; run=2; }
  if((uint64_t)run>best) best=run;
  for(int k=3;k<=run && k<64;k++){ windows[k]++; if(!first_start[k]) first_start[k]=q-gap*(k-1); }
  if(run>=6) printf("CPAP6PLUS len=%d start=%llu gap=%llu end=%llu\n",run,(unsigned long long)(q-gap*(run-1)),(unsigned long long)gap,(unsigned long long)q);
  prev=q; prevgap=gap;
}
int main(int argc,char**argv){
  uint64_t X=strtoull(argv[1],0,10);
  uint64_t B=1ULL<<24; if(argc>2) B=strtoull(argv[2],0,10);
  for(uint64_t c=10;c<=X;c*=10){ checkpoints[ncp++]=c; if(c>X/10) break; }
  uint64_t S=(uint64_t)sqrt((long double)X)+1;
  char*comp=calloc(S+1,1); uint32_t*pr=malloc((S+1)*4); int np=0;
  for(uint64_t i=2;i<=S;i++) if(!comp[i]){pr[np++]=(uint32_t)i; if(i*i<=S) for(uint64_t j=i*i;j<=S;j+=i) comp[j]=1;}
  const int small[5]={3,5,7,11,13}; const uint64_t L=15015;
  unsigned char*pat=malloc(L);
  for(uint64_t g=0;g<L;g++){ uint64_t n=2*g+3; pat[g]=1; for(int i=0;i<5;i++) if(n%small[i]==0) pat[g]=0; }
  unsigned char*blk=malloc(B);
  printf("X=%llu\n",(unsigned long long)X);
  if(X>=2) emit_prime(2);
  for(uint64_t lo=3; lo<=X; lo+=2*B){
    uint64_t hi=lo+2*B-2; if(hi>X) hi=X; if(!(hi&1)) hi--;
    if(hi<lo) break;
    uint64_t n=(hi-lo)/2+1;
    uint64_t off=((lo-3)/2)%L, done=0;
    while(done<n){ uint64_t take=L-off; if(take>n-done) take=n-done; memcpy(blk+done,pat+off,take); done+=take; off=0; }
    if(lo<=13){ const int sp[5]={3,5,7,11,13}; for(int i=0;i<5;i++) if(sp[i]>=lo && sp[i]<=hi) blk[(sp[i]-lo)/2]=1; }
    for(int i=6;i<np;i++){ uint64_t p=pr[i]; uint64_t p2=p*p; if(p2>hi && p>hi) break;
      uint64_t start=p2;
      if(start<lo){ uint64_t r=lo%p; start=lo+((p-r)%p); if(!(start&1)) start+=p; if(start<p2) start=p2; }
      for(uint64_t j=start;j<=hi;j+=2*p) blk[(j-lo)/2]=0;
    }
    for(uint64_t i=0;i<n;i++) if(blk[i]) emit_prime(lo+2*i);
  }
  while(cpi<ncp){ printf("CHECKPOINT %llu pi=%llu\n",(unsigned long long)checkpoints[cpi],(unsigned long long)pi_); cpi++; }
  if(run>=3) maximal[run]++;
  printf("SUMMARY X=%llu pi=%llu best=%llu gaphash=%016llx\n",(unsigned long long)X,(unsigned long long)pi_,(unsigned long long)best,(unsigned long long)hash);
  for(int k=3;k<=10;k++) printf("CPAP k=%d windows=%llu maximal=%llu first_start=%llu\n",k,(unsigned long long)windows[k],(unsigned long long)maximal[k],(unsigned long long)first_start[k]);
  return 0;
}
