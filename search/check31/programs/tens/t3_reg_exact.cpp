// exact version of the reflection bound for all regular pairs.  M = SS^T/4 (integer matrix N = 4M).  For any real B: Z = BB^T >= 0, and with
// rho >= |Z^2-M|_F :  (Z+sqrt(rho))^2 >= Z^2+rho >= M, hence sqrt M <= Z + sqrt(rho) (operator monotonicity).  B = integer matrix / 2^28.
// Q = max_{o,o'} sum_{i!=o} (sqrt M)_ii + sum_{j!=o'} (sqrt M')_jj  <=  same with Z, Z'  + 9 sqrt(rho) + 9 sqrt(rho').
#include <bits/stdc++.h>
using namespace std; const int n=10; typedef __int128 I; typedef long long L;
static void eig(double M[n][n],double V[n][n]){for(int i=0;i<n;i++)for(int j=0;j<n;j++)V[i][j]=i==j;
  for(int sw=0;sw<40;sw++){double o=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)o+=M[i][j]*M[i][j];if(o<1e-28)break;
    for(int p=0;p<n;p++)for(int q=p+1;q<n;q++){double x=M[p][q];if(fabs(x)<1e-18)continue;double th=(M[q][q]-M[p][p])/(2*x),t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)),c=1/sqrt(t*t+1),s=t*c;
      for(int k=0;k<n;k++){double u=M[k][p],v=M[k][q];M[k][p]=c*u-s*v;M[k][q]=s*u+c*v;}
      for(int k=0;k<n;k++){double u=M[p][k],v=M[q][k];M[p][k]=c*u-s*v;M[q][k]=s*u+c*v;}
      for(int k=0;k<n;k++){double u=V[k][p],v=V[k][q];V[k][p]=c*u-s*v;V[k][q]=s*u+c*v;}}}}
// returns an integer upper bound of 2^56 * max_o sum_{i!=o} (sqrt M)_ii
I side(const int*a){int N4[n][n];double M[n][n],V[n][n];for(int i=0;i<n;i++)for(int k=0;k<n;k++){N4[i][k]=10-2*__builtin_popcount(a[i]^a[k]);M[i][k]=N4[i][k]/4.;}
  eig(M,V);L B[n][n];for(int i=0;i<n;i++)for(int k=0;k<n;k++)B[i][k]=llround(V[i][k]*pow(max(M[k][k],0.),.25)*268435456.);
  I Z[n][n];for(int i=0;i<n;i++)for(int k=0;k<n;k++){Z[i][k]=0;for(int l=0;l<n;l++)Z[i][k]+=(I)B[i][l]*B[k][l];}          // scale 2^56, |Z| < 2^59
  // residual, scale 2^112; its entries are divided by 2^50 (rounded away from zero) before squaring
  I s2=0;for(int i=0;i<n;i++)for(int k=0;k<n;k++){I r=0;for(int l=0;l<n;l++)r+=Z[i][l]*Z[l][k];r-=((I)N4[i][k])<<110;if(r<0)r=-r;I q=(r>>50)+1;if(q>>58){puts("residual too large");exit(1);}s2+=q*q;}
  // |res|_F <= sqrt(s2) 2^50/2^112 ; sqrt(rho) 2^56 = sqrt( sqrt(s2) 2^50 )
  I f=(I)sqrtl((long double)s2);while(f*f<s2)f++;I g=f<<50;I h=(I)sqrtl((long double)g);while(h*h<g)h++;
  I s=0,mn=Z[0][0];for(int i=0;i<n;i++){s+=Z[i][i];mn=min(mn,Z[i][i]);}return s-mn+9*h;}
int main(int c,char**v){ifstream f(v[1]);int x;long long N=0,K=0;I top=0;I lim=(I)27<<56;while(f>>x){int a[n],b[n]={0};a[0]=x;for(int i=1;i<n;i++)f>>a[i];N++;for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(a[i]>>j&1)b[j]|=1<<i;
    I q=side(a)+side(b);if(q<lim)top=max(top,q);else{K++;printf("not below 27: %.6f :",(double)q/pow(2.,56));for(int i=0;i<n;i++)printf(" %d",a[i]);puts("");}}
  printf("classes %lld, exact bound below 27 for %lld of them, largest of these %.6f, others %lld\n",N,N-K,(double)top/pow(2.,56),K);}
