// Statistics of 10+10+10 graphs with packed exact totals: total = (value in 1e-12)<<24 | (cross non-edges without common neighbour)<<12 | (irregular same-context pairs)
#include <bits/stdc++.h>
using namespace std; typedef unsigned short u16; typedef long long i64; typedef unsigned long long u64;
#define pc(x) __builtin_popcount(x)
static i64 T[12][12],S[12][12],N[12]; static i64 Z0; static int E0=96; static vector<char> okS(1000000,0),okC(200000,0);
struct G{u16 n[30][3];};
static inline int irrS(int b,int c){return !(b<=1&&c<=1&&b+c>=1);}
static void load(const char*tab,const char*codes){ for(int a=0;a<12;a++)for(int b=0;b<12;b++){T[a][b]=0;S[a][b]=irrS(a,b);} for(int m=0;m<12;m++)N[m]=0; N[0]=1<<12;
  ifstream in(tab); string w; i64 a,b,v; while(in>>w>>a>>b>>v){ if(w=="T")T[a][b]=T[b][a]=v*(1<<24); else if(w=="S")S[a][b]=S[b][a]=v*(1<<24)+irrS(a,b); else if(w=="N")N[a]=v*(1<<24); else if(w=="Z")Z0=v; else if(w=="E")E0=a; }
  ifstream ic(codes); int k; while(ic>>w>>k){ if(w=="s")okS[k]=1; else okC[k]=1; } }
static inline i64 VAL(i64 t){return t>>24;} static inline int N0(i64 t){return (t>>12)&4095;} static inline int IRR(i64 t){return t&4095;}
static i64 total(const G&g,int&E){ i64 t=0; int d=0;
  for(int v=0;v<30;v++){int X=v/10,Y=(X+1)%3,Z=(X+2)%3; int a=pc(g.n[v][Y]),b=pc(g.n[v][Z]); d+=a+b; t+=T[a][b];
    for(int w=v+1;w<30;w++){ int W=w/10; if(W==X)t+=S[pc(g.n[v][Y]&g.n[w][Y])][pc(g.n[v][Z]&g.n[w][Z])]; else if(!(g.n[v][W]>>(w%10)&1)){int R=3-X-W; t+=N[pc(g.n[v][R]&g.n[w][R])];} } }
  E=d/2; return t; }
static bool valid(const G&g){ for(int v=0;v<30;v++){ if(g.n[v][v/10])return false; for(int w=0;w<30;w++)if(v!=w&&((g.n[v][w/10]>>(w%10)&1)!=(g.n[w][v/10]>>(v%10)&1)))return false; for(int w=v+1;w<30;w++)if(g.n[v][w/10]>>(w%10)&1)for(int R=0;R<3;R++)if(g.n[v][R]&g.n[w][R])return false; } return true; }
// pair types of the averaged model (codes as in the coordinator's table file, contexts in increasing order, i<j)
static int badpairs(const G&g){ int bad=0; for(int X=0;X<3;X++){int Y=X==0?1:0,Z=X==2?1:2; for(int i=10*X;i<10*X+10;i++)for(int j=i+1;j<10*X+10;j++){unsigned x=g.n[i][Y],u=g.n[j][Y],y=g.n[i][Z],w=g.n[j][Z]; int k=pc(x&~u)*100000+pc(u&~x)*10000+pc(x&u)*1000+pc(y&~w)*100+pc(w&~y)*10+pc(y&w); if(pc(x&~u)>9||pc(u&~x)>9||pc(x&u)>9||pc(y&~w)>9||pc(w&~y)>9||pc(y&w)>9||!okS[k])bad++;}
   for(int Q=X+1;Q<3;Q++){int R=3-X-Q; for(int i=10*X;i<10*X+10;i++)for(int j=10*Q;j<10*Q+10;j++){int e=g.n[i][Q]>>(j-10*Q)&1; unsigned y=g.n[i][R],w=g.n[j][R]; int a=pc(g.n[j][X])-e,b=pc(g.n[i][Q])-e,c=pc(y&~w),d=pc(w&~y),m=pc(y&w); if(a>9||b>9||c>9||d>9||m>9||!okC[e*100000+a*10000+b*1000+c*100+d*10+m])bad++;}}} return bad; }
static vector<G> readg(const char*fn){ vector<G> r; ifstream is(fn); string l; while(getline(is,l)){istringstream s(l);G g;bool ok=true;for(int v=0;v<30;v++)for(int x=0;x<3;x++){unsigned q;if(!(s>>q))ok=false;g.n[v][x]=q;} if(ok)r.push_back(g);} return r; }
static void printg(FILE*f,const G&g){ for(int v=0;v<30;v++)for(int x=0;x<3;x++)fprintf(f," %u",g.n[v][x]); fputc('\n',f); }
static u64 rs[2]; static inline u64 rng(){u64 a=rs[0],b=rs[1];rs[0]=b;a^=a<<23;rs[1]=a^b^(a>>17)^(b>>26);return rs[1]+b;} static inline unsigned rnd(unsigned k){return (unsigned)((rng()>>32)*(u64)k>>32);} static inline double uni(){return ((rng()>>11)+0.5)*0x1.0p-53;}
static void seedrng(u64 s){ auto sm=[&]{u64 z=(s+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}; rs[0]=sm();rs[1]=sm(); }
// ---- options of one vertex: all maximal independent sets (p,q) of the bipartite graph between the two other contexts
struct Opt{u16 p,q;}; 
static int closedsets(const G&g,int X,Opt*o,int dmax=8,int tmax=10){ int Y=(X+1)%3,Z=(X+2)%3; static u16 U[1024],V[1024]; U[0]=V[0]=0; for(int l=0;l<10;l++){u16 a=g.n[10*Y+l][Z],b=g.n[10*Z+l][Y]; int k=1<<l; for(int s=0;s<k;s++){U[s|k]=U[s]|a;V[s|k]=V[s]|b;}}
  int c=0; for(int s=1;s<1024;s++){ int q=1023&~U[s]; if(!q||(1023&~V[q])!=s)continue; int a=pc(s),b=pc(q); if(a>dmax||b>dmax||a+b>tmax)continue; o[c++]={(u16)s,(u16)q}; } return c; }
// ---- gains of giving vertex v (removed from g) the neighbourhood (p,q)
struct Gain{ int X,Y,Z,v; const G*g; i64 A[1024],B[1024],RL[10][32],RH[10][32]; u16 yZ[10],zY[10],xa[9],xb[9]; 
  void prep(const G&h,int vv){ g=&h; v=vv; X=v/10;Y=(X+1)%3;Z=(X+2)%3; u16 yX[10],zX[10]; for(int i=0;i<10;i++){yX[i]=h.n[10*Y+i][X];yZ[i]=h.n[10*Y+i][Z];zX[i]=h.n[10*Z+i][X];zY[i]=h.n[10*Z+i][Y];}
    int c=0; for(int i=0;i<10;i++)if(10*X+i!=v){xa[c]=h.n[10*X+i][Y];xb[c++]=h.n[10*X+i][Z];}
    static i64 R[512]; A[0]=B[0]=0;
    for(int side=0;side<2;side++){ u16*nx=side?zX:yX,*no=side?zY:yZ; i64*D=side?B:A; for(int l=0;l<10;l++){ int a=pc(nx[l]),b=pc(no[l]); i64 t=T[a+1][b]-T[a][b]; int k=1<<l; R[0]=0; for(int m=0;m<l;m++){ int cx=pc(nx[l]&nx[m]),co=pc(no[l]&no[m]); i64 w=S[cx+1][co]-S[cx][co]; int h2=1<<m; for(int s=0;s<h2;s++)R[s|h2]=R[s]+w; } for(int s=0;s<k;s++)D[s|k]=D[s]+t+R[s]; } }
    for(int y=0;y<10;y++){ RL[y][0]=RH[y][0]=0; for(int z=0;z<10;z++){ i64 w; if(yZ[y]>>z&1)w=0; else{int m=pc(yX[y]&zX[z]); w=N[m+1]-N[m];} i64*D=z<5?RL[y]:RH[y]; int h2=1<<(z%5); for(int s=0;s<h2;s++)D[s|h2]=D[s]+w; } } }
  inline i64 operator()(unsigned p,unsigned q)const{ int a=pc(p),b=pc(q); i64 t=T[a][b]+A[p]+B[q]-(i64)(a+b)*(1<<12); for(unsigned r=p;r;r&=r-1){int y=__builtin_ctz(r); t+=RL[y][q&31]+RH[y][q>>5];} for(int i=0;i<10;i++)t+=N[pc(q&yZ[i])]+N[pc(p&zY[i])]; for(int i=0;i<9;i++)t+=S[pc(p&xa[i])][pc(q&xb[i])]; return t; } };
static inline void removev(G&g,int v){ int X=v/10; u16 m=~(1<<(v%10)); for(int W=0;W<3;W++)if(W!=X){for(unsigned r=g.n[v][W];r;r&=r-1)g.n[10*W+__builtin_ctz(r)][X]&=m; g.n[v][W]=0;} }
static inline void insertv(G&g,int v,unsigned p,unsigned q){ int X=v/10,Y=(X+1)%3,Z=(X+2)%3; u16 m=1<<(v%10); g.n[v][Y]=p;g.n[v][Z]=q; for(unsigned r=p;r;r&=r-1)g.n[10*Y+__builtin_ctz(r)][X]|=m; for(unsigned r=q;r;r&=r-1)g.n[10*Z+__builtin_ctz(r)][X]|=m; }

// random start: random edge order, no triangle, at most 4 neighbours per side and 7 in total, then completed to a maximal graph
static G randomstart(){ G g; memset(&g,0,sizeof g); vector<pair<int,int>> pr; for(int i=0;i<30;i++)for(int j=i+1;j<30;j++)if(i/10!=j/10)pr.push_back({i,j}); for(int cap=0;cap<2;cap++){ for(int i=pr.size()-1;i>0;i--)swap(pr[i],pr[rnd(i+1)]); for(auto[i,j]:pr){int I=i/10,J=j/10,R=3-I-J; if(g.n[i][J]>>(j%10)&1)continue; if(g.n[i][R]&g.n[j][R])continue; int di=pc(g.n[i][J]),dj=pc(g.n[j][I]); if(!cap&&(di>=4||dj>=4||di+pc(g.n[i][R])>=7||dj+pc(g.n[j][R])>=7))continue; g.n[i][J]|=1<<(j%10); g.n[j][I]|=1<<(i%10);} } return g; }
