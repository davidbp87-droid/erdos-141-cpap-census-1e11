// Independent alternative census for Erdos #141: segmented BITSET odd sieve,
// different block size, no presieve, primes extracted word-by-word via ctz.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
static uint64_t pi_=0, prev=0, prevgap=0; static int run=1;
static uint64_t windows[64]={0}, maximal[64]={0}, best=0, hash=1469598103934665603ULL;
static uint64_t checkpoints[20]; static int ncp=0,cpi=0; static uint64_t first_start[64]={0};
static void emit_prime(uint64_t q){
  while(cpi<ncp && q>checkpoints[cpi]){ printf("CHECKPOINT %llu pi=%llu\n",(unsigned long long)checkpoints[cpi],(unsigned long long)pi_); cpi++; }
  pi_++; if(prev==0){prev=q;return;}
  uint64_t gap=q-prev;
  hash^=(gap&0xff); hash*=1099511628211ULL; hash^=((gap>>8)&0xff); hash*=1099511628211ULL;
  if(gap==prevgap) run++; else { if(run>=3) maximal[run]++; run=2; }
  if((uint64_t)run>best) best=run;
  for(int k=3;k<=run && k<64;k++){ windows[k]++; if(!first_start[k]) first_start[k]=q-gap*(k-1); }
  if(run>=6) printf("CPAP6PLUS len=%d start=%llu gap=%llu end=%llu\n",run,(unsigned long long)(q-gap*(run-1)),(unsigned long long)gap,(unsigned long long)q);
  prev=q; prevgap=gap;
}
int main(int argc,char**argv){
  uint64_t X=strtoull(argv[1],0,10);
  uint64_t B=1ULL<<21; if(argc>2) B=strtoull(argv[2],0,10); // odd slots, multiple of 64
  for(uint64_t c=10;c<=X;c*=10){ checkpoints[ncp++]=c; if(c>X/10) break; }
  uint64_t S=(uint64_t)sqrt((long double)X)+1;
  char*comp=calloc(S+1,1); uint32_t*pr=malloc((S+1)*4); int np=0;
  for(uint64_t i=2;i<=S;i++) if(!comp[i]){pr[np++]=(uint32_t)i; if(i*i<=S) for(uint64_t j=i*i;j<=S;j+=i) comp[j]=1;}
  uint64_t W=B/64; uint64_t*bits=malloc(W*8);
  printf("X=%llu\n",(unsigned long long)X);
  if(X>=2) emit_prime(2);
  for(uint64_t lo=3; lo<=X; lo+=2*B){
    uint64_t hi=lo+2*B-2; if(hi>X) hi=X; if(!(hi&1)) hi--; if(hi<lo) break;
    uint64_t n=(hi-lo)/2+1; uint64_t w=(n+63)/64;
    for(uint64_t i=0;i<w;i++) bits[i]=~0ULL;
    if(n%64) bits[w-1]=(1ULL<<(n%64))-1;
    for(int i=1;i<np;i++){ uint64_t p=pr[i]; uint64_t p2=p*p; if(p2>hi && p>hi) break;
      uint64_t start=p2;
      if(start<lo){ uint64_t r=lo%p; start=lo+((p-r)%p); if(!(start&1)) start+=p; if(start<p2) start=p2; }
      for(uint64_t j=(start-lo)/2;j<n;j+=p) bits[j>>6]&=~(1ULL<<(j&63));
    }
    for(uint64_t i=0;i<w;i++){ uint64_t word=bits[i];
      while(word){ int b=__builtin_ctzll(word); emit_prime(lo+2*(i*64+b)); word&=word-1; }
    }
  }
  while(cpi<ncp){ printf("CHECKPOINT %llu pi=%llu\n",(unsigned long long)checkpoints[cpi],(unsigned long long)pi_); cpi++; }
  if(run>=3) maximal[run]++;
  printf("SUMMARY X=%llu pi=%llu best=%llu gaphash=%016llx\n",(unsigned long long)X,(unsigned long long)pi_,(unsigned long long)best,(unsigned long long)hash);
  for(int k=3;k<=10;k++) printf("CPAP k=%d windows=%llu maximal=%llu first_start=%llu\n",k,(unsigned long long)windows[k],(unsigned long long)maximal[k],(unsigned long long)first_start[k]);
  return 0;
}
