/* Revision v2: busqueda directa propia para (5,2),(5,3),(5,4) hasta n<=N5 y (6,3) hasta n<=N6.
   M(n,k) por lcm exacto en u128; lado m: P_l(m) = d*V con d | (l-1)!, m ~ (dV)^(1/l), se prueban m vecinos
   y se compara M(m,l) exacto. Imprime toda igualdad (disjunta o no). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128;
static u128 gcd(u128 a,u128 b){while(b){u128 t=a%b;a=b;b=t;}return a;}
static u128 Mf(u128 n,int k){u128 r=1;for(int i=1;i<=k;i++){u128 x=n+i;r=r/gcd(r,x)*x;}return r;}
static u128 Pf(u128 m,int l){u128 r=1;for(int i=1;i<=l;i++)r*=(m+i);return r;}
static void pr(u128 x,char*b){char t[64];int i=0;if(!x){b[0]='0';b[1]=0;return;}while(x){t[i++]='0'+(int)(x%10);x/=10;}for(int j=0;j<i;j++)b[j]=t[i-1-j];b[i]=0;}
int main(int argc,char**argv){
  long N5=atol(argv[1]),N6=atol(argv[2]);
  int K[4]={5,5,5,6},L[4]={2,3,4,3};
  for(int c=0;c<4;c++){int k=K[c],l=L[c];long N=(k==5)?N5:N6;int f=1;for(int i=2;i<l;i++)f*=i;long hits=0;
    for(long n=0;n<=N;n++){u128 V=Mf(n,k);
      for(int d=1;d<=f;d++){if(f%d)continue;u128 W=V*d; long double r=powl((long double)W,1.0L/l); long m0=(long)r - l;
        for(long m=(m0<0?0:m0);m<=m0+l+2;m++){u128 P=Pf(m,l); if(P==W && Mf(m,l)==V){char b[64];pr(V,b);
            printf("%s M(%ld,%d)=M(%ld,%d)=%s\n", m>=n+k?"SOL":"(no disjunta)",n,k,m,l,b);hits++;}}}}
    printf("fin (%d,%d) n<=%ld hits=%ld\n",k,l,N,hits);fflush(stdout);}
  return 0;}
