// necessary conditions on the graph of a dimension-19 realization with contexts 10+10+10 (all monotone under adding edges):
// every pair of contexts: perfect matching (Theorem 3.19) and connected (Section 3.2); any two events of a context joined by a path a-b-c-a' (Proposition 3.13);
// at most 13 mutually orthogonal events (Proposition 3.48); never six events with pairwise disjoint neighbourhoods in another context (Theorem 3.20)
#include <cstdint>
struct Elig{ unsigned n[30][3]; // neighbour masks per context
 static int pc(unsigned x){return __builtin_popcount(x);}
 bool aug(int i,int Y,unsigned&seen,int*mt)const{unsigned m=n[i][Y]&~seen;while(m){int j=__builtin_ctz(m);seen|=1u<<j;if(mt[j]<0||aug(mt[j],Y,seen,mt)){mt[j]=i;return true;}m=n[i][Y]&~seen;}return false;}
 bool matching(int X,int Y)const{int mt[10];for(int j=0;j<10;j++)mt[j]=-1;for(int i=10*X;i<10*X+10;i++){unsigned s=0;if(!aug(i,Y,s,mt))return false;}return true;}
 bool connected(int X,int Y)const{unsigned a=1,b=0;while(true){unsigned b2=0,a2=a;for(unsigned m=a;m;m&=m-1)b2|=n[10*X+__builtin_ctz(m)][Y];for(unsigned m=b2;m;m&=m-1)a2|=n[10*Y+__builtin_ctz(m)][X];if(a2==a&&b2==b)break;a=a2;b=b2;}return a==1023&&b==1023;}
 bool paths()const{for(int v=0;v<30;v++){int X=v/10,Y=(X+1)%3,Z=(X+2)%3;unsigned r=0,s=0;for(unsigned m=n[v][Y];m;m&=m-1)s|=n[10*Y+__builtin_ctz(m)][Z];for(unsigned m=s;m;m&=m-1)r|=n[10*Z+__builtin_ctz(m)][X];s=0;for(unsigned m=n[v][Z];m;m&=m-1)s|=n[10*Z+__builtin_ctz(m)][Y];for(unsigned m=s;m;m&=m-1)r|=n[10*Y+__builtin_ctz(m)][X];if((r|1u<<(v%10))!=1023)return false;}return true;}
 static int mis(const unsigned*a,unsigned P,int need){ // is there an independent set of size need inside P
  if(need<=0)return 1;if(pc(P)<need)return 0;int bv=-1,bd=-1;for(unsigned m=P;m;m&=m-1){int v=__builtin_ctz(m),d=pc(a[v]&P);if(d<=1)return mis(a,P&~(a[v]|1u<<v),need-1);if(d>bd){bd=d;bv=v;}}
  if(bd==2){int c=0;unsigned Q=P;while(Q){unsigned C=Q&-Q,o=0;while(C!=o){o=C;for(unsigned m=C;m;m&=m-1)C|=a[__builtin_ctz(m)]&P;}c+=pc(C)/2;Q&=~C;}return c>=need;}
  return mis(a,P&~(a[bv]|1u<<bv),need-1)||mis(a,P&~(1u<<bv),need);}
 bool alpha(int k)const{unsigned a[30];for(int v=0;v<30;v++)a[v]=n[v][0]|n[v][1]<<10|n[v][2]<<20;return mis(a,(1u<<30)-1,k);} // independent set of size k exists
 static int disj(const unsigned*N,unsigned P,int need){if(need<=0)return 1;while(P){if(pc(P)<need)return 0;int v=__builtin_ctz(P);P&=P-1;unsigned Q=0;for(unsigned m=P;m;m&=m-1){int w=__builtin_ctz(m);if(!(N[v]&N[w]))Q|=1u<<w;}if(disj(N,Q,need-1))return 1;}return 0;}
 int why()const{for(int X=0;X<3;X++)for(int Y=X+1;Y<3;Y++){if(!matching(X,Y))return 1;if(!connected(X,Y))return 2;}if(!paths())return 3;for(int X=0;X<3;X++)for(int Y=0;Y<3;Y++)if(X!=Y){unsigned N[10];for(int i=0;i<10;i++)N[i]=n[10*X+i][Y];if(disj(N,1023,6))return 4;}if(alpha(14))return 5;return 0;}
};
