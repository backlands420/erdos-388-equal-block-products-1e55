/* Erdos #388: all equalities (m1+1)...(m1+k1) = (m2+1)...(m2+k2), k1 > k2 >= 4, m >= 0, common value <= B.
   Streams P_k(m), k = 5..K, each increasing in m, are merged by value (binary heap) inside value chunks;
   equal neighbours are collisions between two lengths >= 5. Length 4 is tested on every popped value:
   m(m+1)(m+2)(m+3) + 1 = (m^2+3m+1)^2, so P = P_4(m) iff P+1 = s^2 with 4s+5 = (2m+3)^2.
   Chunks are cut at equal steps of the k=5 argument and processed in parallel (OpenMP, dynamic).
   Output: every collision, per-k counts, per-k last m, and a checksum (sum of all P mod 2^64). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gmp.h>
#include <omp.h>
#define KMAX 64
static mpz_t B; static int K;
static void Pk(mpz_t r,int k,unsigned long m){ mpz_set_ui(r,1); for(int i=1;i<=k;i++) mpz_mul_ui(r,r,m+i); }
/* least m >= 0 with P_k(m) >= v */
static unsigned long first_m(int k,const mpz_t v){
  double dv=mpz_get_d(v); double est=pow(dv,1.0/k)-(k-1)/2.0-3; unsigned long m = est>0? (unsigned long)est:0;
  mpz_t t; mpz_init(t);
  for(;;){ Pk(t,k,m); if(mpz_cmp(t,v)>=0 && m>0){ m--; continue;} break; }
  for(;;){ Pk(t,k,m); if(mpz_cmp(t,v)<0){ m++; continue;} break; }
  mpz_clear(t); return m; }
typedef struct { mpz_t P; unsigned long m; int k; } S;
static void sw(S*a,S*b){S t=*a;*a=*b;*b=t;}
static int less(S*a,S*b){ int c=mpz_cmp(a->P,b->P); return c<0 || (c==0 && a->k>b->k); }
static void down(S*h,int n,int i){ for(;;){int l=2*i+1,r=l+1,s=i; if(l<n&&less(&h[l],&h[s]))s=l; if(r<n&&less(&h[r],&h[s]))s=r; if(s==i)return; sw(&h[i],&h[s]); i=s;} }
int main(int argc,char**argv){
  mpz_init_set_str(B,argv[1],10); int NCH = argc>2? atoi(argv[2]):256;
  { mpz_t f; mpz_init(f); K=4; for(int k=5;k<KMAX;k++){ Pk(f,k,0); if(mpz_cmp(f,B)<=0) K=k; } mpz_clear(f); }
  unsigned long M5 = first_m(5,B); /* P_5(M5) >= B */
  fprintf(stderr,"K=%d M5=%lu chunks=%d\n",K,M5,NCH);
  unsigned long long cnt[KMAX]={0}, cnt4=0, csum=0; unsigned long lastm[KMAX]={0};
  int ncol=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:cnt4,csum,ncol)
  for(int c=0;c<NCH;c++){
    mpz_t lo,hi,prev,s,t; mpz_inits(lo,hi,prev,s,t,NULL);
    unsigned long a=(unsigned long)((unsigned __int128)M5*c/NCH), b=(unsigned long)((unsigned __int128)M5*(c+1)/NCH);
    if(c==0) mpz_set_ui(lo,0); else Pk(lo,5,a);
    if(c==NCH-1) mpz_add_ui(hi,B,1); else Pk(hi,5,b);   /* chunk = [lo,hi) */
    S h[KMAX]; int n=0; unsigned long long lc[KMAX]={0}; unsigned long lm[KMAX]={0};
    for(int k=5;k<=K;k++){ unsigned long m = first_m(k,lo); mpz_init(h[n].P); Pk(h[n].P,k,m);
      if(mpz_cmp(h[n].P,hi)<0){ h[n].m=m; h[n].k=k; n++; } else mpz_clear(h[n].P); }
    for(int i=n/2-1;i>=0;i--) down(h,n,i);
    int rk[KMAX],rl=0; unsigned long rm[KMAX]; mpz_set_si(prev,-1);
    while(n>0){
      S*x=&h[0]; int k=x->k; unsigned long m=x->m;
      lc[k]++; lm[k]=m; csum += mpz_get_ui(x->P);
      if(mpz_cmp(x->P,prev)!=0) rl=0;
      for(int q=0;q<rl;q++){ /* every earlier block with the same value */
        unsigned long a1=rm[q]+1,e1=rm[q]+rk[q],a2=m+1,e2=m+k; int dis=(e1<a2)||(e2<a1); if(dis) ncol++;
        #pragma omp critical
        { gmp_printf("%s [%lu..%lu] (k=%d) = [%lu..%lu] (k=%d) = %Zd\n",dis?"DISJOINT":"overlap",a1,e1,rk[q],a2,e2,k,x->P); fflush(stdout);} }
      if(rl<KMAX){ rk[rl]=k; rm[rl]=m; rl++; }
      mpz_add_ui(t,x->P,1);
      if(mpz_perfect_square_p(t)){ mpz_sqrt(s,t); mpz_mul_ui(t,s,4); mpz_add_ui(t,t,5);
        if(mpz_perfect_square_p(t)){ mpz_sqrt(t,t); mpz_sub_ui(t,t,3); if(mpz_cmp_ui(t,0)>=0 && mpz_even_p(t)){ mpz_tdiv_q_2exp(t,t,1); cnt4++;
          #pragma omp critical
          { unsigned long a4=mpz_get_ui(t), a1=m+1, e1=m+k; int dis = (e1<a4)||(a4+3<a1);
            gmp_printf("%s [%lu..%lu] (k=%d) = [%lu..%lu] (k=4) = %Zd\n",dis?"DISJOINT":"overlap",a1,e1,k,a4,a4+3,x->P); fflush(stdout); if(dis) ncol++; } } }
        else {
          #pragma omp critical
          { gmp_printf("SQUARE+1 (not length 4) k=%d m=%lu P=%Zd\n",k,m,x->P); fflush(stdout);} } }
      mpz_set(prev,x->P);
      /* advance stream: P_k(m+1) = P_k(m) * (m+k+1) / (m+1) */
      mpz_mul_ui(x->P,x->P,m+k+1); mpz_divexact_ui(x->P,x->P,m+1); x->m=m+1;
      if(mpz_cmp(x->P,hi)>=0){ mpz_clear(x->P); h[0]=h[n-1]; n--; }
      if(n>0) down(h,n,0);
    }
    #pragma omp critical
    { for(int k=5;k<=K;k++){ cnt[k]+=lc[k]; if(lc[k] && lm[k]>lastm[k]) lastm[k]=lm[k]; } }
    mpz_clears(lo,hi,prev,s,t,NULL);
  }
  gmp_printf("# B=%Zd K=%d disjoint_collisions=%d checksum(sum P mod 2^64)=%llu\n",B,K,ncol,csum);
  printf("# per k: count of products <= B (= 1 + max m), max m\n");
  for(int k=5;k<=K;k++) printf("# k=%d count=%llu maxm=%lu\n",k,cnt[k],lastm[k]);
  return 0; }
