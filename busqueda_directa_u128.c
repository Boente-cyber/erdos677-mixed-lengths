/* Revisor: busqueda directa independiente de M(n,k)=M(m,l), m>=n+k, l<k.
   Para cada n<=N: X=M(n,k); para cada divisor d de (l-1)! (solo usa F1, no la lista de valores de D_l)
   se resuelve P_l(m)=d*X por raices enteras (l=2: 4dX+1 cuadrado; l=3: raiz cubica; l=4: dX+1=Z^2,
   Z=b^2+3b+1) y se comprueba M(m,l)==X exactamente. Aritmetica u128; N limitado para no desbordar.
   uso: r4 k l N0 N1 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128; typedef unsigned long long u64;
static u64 g64(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
static u128 Mlcm(u64 n,int k){u128 L=n+1;for(int i=2;i<=k;i++){u64 v=n+i;u64 r=(u64)(L%v);u64 g=g64(v,r);L=L*(v/g);}return L;}
static u128 Pr(u64 m,int l){u128 p=1;for(int i=1;i<=l;i++)p*=(u128)(m+i);return p;}
static int isq(u128 x,u64*r){ long double s=sqrtl((long double)x); u64 t=(u64)s; if(t>2)t-=2; else t=0;
  while((u128)(t+1)*(t+1)<=x)t++; *r=t; return (u128)t*t==x;}
static void pr(u128 x){char b[50];int i=49;b[i]=0;if(!x){printf("0");return;}while(x){b[--i]='0'+(int)(x%10);x/=10;}printf("%s",b+i);}
static long long hits=0;
static void check(u64 n,int k,long long m,int l,u128 X){
  if(m<0) return; if(Mlcm((u64)m,l)!=X) return;
  printf("%s M(%llu,%d)=M(%lld,%d)=", (m>=(long long)(n+k))?"SOL":"(no disjunta)", n,k,m,l); pr(X); printf("\n"); fflush(stdout); hits++; }
int main(int c,char**v){int k=atoi(v[1]),l=atoi(v[2]);u64 N0=strtoull(v[3],0,10),N1=strtoull(v[4],0,10);
  int ds[8],nd=0,f=1;for(int i=2;i<l;i++)f*=i;for(int d=1;d<=f;d++)if(f%d==0)ds[nd++]=d;
  for(u64 n=N0;n<=N1;n++){u128 X=Mlcm(n,k);
    for(int j=0;j<nd;j++){u128 T=X*(u128)ds[j];
      if(l==2){u64 Y; if(isq(4*T+1,&Y)&&Y>=3&&(Y&1)) check(n,k,(long long)((Y-3)/2),2,X);}
      else if(l==3){long double cr=cbrtl((long double)T); long long t=(long long)cr; /* P3(m)=(m+1)(m+2)(m+3)~(m+2)^3 */
        for(long long m=t-5;m<=t+2;m++) if(m>=0&&Pr((u64)m,3)==T) check(n,k,m,3,X);}
      else if(l==4){u64 Z; if(isq(T+1,&Z)){u64 s; if(isq(4*(u128)Z+5,&s)&&s>=5&&(s&1)){long long b=((long long)s-3)/2; check(n,k,b-1,4,X);}}}
    }}
  fprintf(stderr,"fin k=%d l=%d n en [%llu,%llu] hits=%lld\n",k,l,N0,N1,hits);return 0;}
