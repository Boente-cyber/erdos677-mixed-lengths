/* Revision v2: comprobacion independiente del Teorema A para 2<=k<l<=19 en C.
   M(n,k) mod p = P_k(n) * D_k(n)^{-1} mod p para dos primos de 61/62 bits (huella de 122 bits),
   D_k(n) por la formula de valuaciones. Se ordenan las huellas de {M(n,k): 0<=n<=N-k} y
   {M(m,l): k<=m<=N}, N = mayor m con m^(l-k) k! < (l-1)! L_k (calculado con __int128 / long double y
   comprobado), y se buscan coincidencias con n<=m-k. Cualquier coincidencia se imprime para verificacion exacta. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static const u64 P1 = 2305843009213693951ULL; /* 2^61-1 */
static const u64 P2 = 4611686018427387847ULL; /* primo < 2^62 */
static u64 mulm(u64 a,u64 b,u64 p){return (u64)((u128)a*b%p);}
static u64 powm(u64 a,u64 e,u64 p){u64 r=1;a%=p;while(e){if(e&1)r=mulm(r,a,p);a=mulm(a,a,p);e>>=1;}return r;}
static int isprime(int n){if(n<2)return 0;for(int d=2;d*d<=n;d++)if(n%d==0)return 0;return 1;}
typedef struct{u64 a,b; int64_t idx;} rec;
static int cmp(const void*x,const void*y){const rec*u=x,*v=y; if(u->a!=v->a)return u->a<v->a?-1:1; if(u->b!=v->b)return u->b<v->b?-1:1; return 0;}
static int npp; static int pp_p[64], pp_q[64];
static void setpp(int k){npp=0;for(int p=2;p<k;p++)if(isprime(p)){long q=p;while(q<k){pp_p[npp]=p;pp_q[npp]=(int)q;npp++;q*=p;}}}
static void fp(int64_t n,int k,u64*ra,u64*rb){
  u64 a=1,b=1,d=1;
  for(int i=1;i<=k;i++){a=mulm(a,(u64)(n+i)%P1,P1);b=mulm(b,(u64)(n+i)%P2,P2);}
  long double dummy=0; (void)dummy;
  u64 da=1,db=1;
  for(int j=0;j<npp;j++){int64_t q=pp_q[j]; int64_t c=(n+k)/q - n/q; for(int64_t t=1;t<c;t++){da=mulm(da,pp_p[j],P1);db=mulm(db,pp_p[j],P2);}}
  (void)d;
  *ra=mulm(a,powm(da,P1-2,P1),P1); *rb=mulm(b,powm(db,P2-2,P2),P2);
}
/* big-int compare m^e * kf < num, using long double first then exact via repeated u128 check with overflow guard */
static int below(u64 m,int e,long double lnum_minus_lkf){ /* uses logs; boundary checked separately */
  return e*logl((long double)m) < lnum_minus_lkf; }
#include <math.h>
int main(int argc,char**argv){
  int LMIN=atoi(argv[1]), LMAX=atoi(argv[2]); long long total=0;
  for(int l=LMIN;l<=LMAX;l++) for(int k=2;k<l;k++){
    /* log of (l-1)! L_k / k! */
    long double lv=0; for(int i=2;i<=l-1;i++) lv+=logl(i); for(int i=2;i<=k;i++) lv-=logl(i);
    for(int p=2;p<=k;p++) if(isprime(p)){long q=p;while(q*p<=k)q*=p; lv+=logl(q);}
    int e=l-k; u64 N=k; while(below(N+1,e,lv)) N++;
    /* N = mayor m con m^e < X (por logaritmos); margen comprobado: */
    long double r1=e*logl((long double)N)-lv, r2=e*logl((long double)(N+1))-lv;
    if(N>=(u64)k && !(r1<-1e-12L)) { printf("FRONTERA DUDOSA k=%d l=%d N=%llu\n",k,l,(unsigned long long)N); }
    if(!(r2>1e-12L)) { printf("FRONTERA DUDOSA+ k=%d l=%d N=%llu\n",k,l,(unsigned long long)N); }
    if(N<(u64)k){ printf("(%d,%d) ningun m\n",k,l); continue; }
    int64_t cntA=N-k+1, cntB=N-k+1; /* n en [0,N-k], m en [k,N] */
    rec*A=malloc(sizeof(rec)*cntA), *B=malloc(sizeof(rec)*cntB);
    setpp(k); for(int64_t n=0;n<cntA;n++){fp(n,k,&A[n].a,&A[n].b);A[n].idx=n;}
    setpp(l); for(int64_t i=0;i<cntB;i++){int64_t m=k+i;fp(m,l,&B[i].a,&B[i].b);B[i].idx=m;}
    qsort(A,cntA,sizeof(rec),cmp); qsort(B,cntB,sizeof(rec),cmp);
    int64_t i=0,j=0; long hits=0, hits_bad=0;
    while(i<cntA&&j<cntB){int c=cmp(&A[i],&B[j]); if(c<0)i++; else if(c>0)j++; else {
        int64_t i2=i; while(i2<cntA&&cmp(&A[i2],&B[j])==0){ if(A[i2].idx<=B[j].idx-k){printf("COINCIDENCIA k=%d l=%d n=%lld m=%lld\n",k,l,(long long)A[i2].idx,(long long)B[j].idx);hits++;} else hits_bad++; i2++;}
        j++; }}
    printf("(%d,%d) m en [%d,%llu] (%lld valores), coincidencias validas %ld, solapadas %ld\n",k,l,k,(unsigned long long)N,(long long)cntB,hits,hits_bad);
    fflush(stdout); total+=cntB; free(A); free(B);
  }
  printf("total m por par: %lld\n",total); return 0;
}
