// Random walk on maximal triangle-free (10,10,10) graphs that satisfy the conditions of the model (no twins, at most one leaf per context, no isolated pair of leaves,
// degree sums at most 10, connected pair graphs). Aim: every edge class (d,h) of the model occurs in one of the graphs written.
// usage: walk START.txt WANT.txt SECONDS SEED > graphs   START: one graph per line, 30 hexadecimal numbers (neighbour masks); WANT: lines  a b c d  for d=(a,b), h=(c,d)
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <set>
#include <random>
#include <algorithm>
#include <chrono>
using namespace std; typedef unsigned u; typedef array<u,30> G; mt19937_64 rng;
static const u MASK[3]={1023u,1023u<<10,1023u<<20}; inline int pc(u x){return __builtin_popcount(x);} inline int deg(const G&N,int i,int c){return pc(N[i]&MASK[c]);}
void add(G&N,int i,int j){N[i]|=1u<<j;N[j]|=1u<<i;} void del(G&N,int i,int j){N[i]&=~(1u<<j);N[j]&=~(1u<<i);}
vector<pair<int,int>> P;
void complete(G&N){shuffle(P.begin(),P.end(),rng); for(auto&q:P){int a=q.first,b=q.second; if(!(N[a]>>b&1)&&!(N[a]&N[b])) add(N,a,b);}}
bool good(const G&N){
  for(int i=0;i<30;i++){int c=i/10,x=deg(N,i,(c+1)%3),y=deg(N,i,(c+2)%3); if(x<1||y<1||x+y>10||max(x,y)<2) return false;}
  for(int c=0;c<3;c++){int l=0; for(int i=10*c;i<10*c+10;i++) if(deg(N,i,(c+1)%3)==1||deg(N,i,(c+2)%3)==1) l++; if(l>1) return false;
    for(int i=10*c;i<10*c+10;i++) for(int j=10*c;j<i;j++){int n[2][3]; for(int t=0;t<2;t++){u m=MASK[(c+1+t)%3]; n[t][0]=pc(N[i]&~N[j]&m); n[t][1]=pc(N[j]&~N[i]&m); n[t][2]=pc(N[i]&N[j]&m); if(!n[t][0]&&!n[t][1]) return false;}
      for(int t=0;t<2;t++){int*x=n[t],*z=n[1-t]; int s=x[0]+x[1]+x[2]; if((x[0]>0)!=(z[1]>0)||(x[1]>0)!=(z[0]>0)||s<2||z[2]>10-s) return false;}
      if(!(n[0][0]*n[1][1]||n[0][1]*n[1][0])) return false;}}
  for(int i=0;i<30;i++) for(int j=i+1;j<30;j++){int a=i/10,b=j/10; if(a==b) continue; int c=3-a-b,da=deg(N,i,b),db=deg(N,j,a); if(N[i]>>j&1){if(da==1&&db==1) return false;} else {int m=pc(N[i]&N[j]&MASK[c]); if(!m||m>10-max(da,db)) return false;}}
  for(int a=0;a<3;a++) for(int b=0;b<a;b++){u seen=1u<<(10*a),nw=seen; while(nw){u x=0; while(nw){int l=__builtin_ctz(nw); x|=N[l]; nw&=nw-1;} nw=x&(MASK[a]|MASK[b])&~seen; seen|=nw;} if(pc(seen)<20) return false;}
  return true;}
typedef array<int,4> K;
int dist(const G&N,const K&t){int best=99; for(int i=0;i<30;i++) for(int j=0;j<30;j++) if(N[i]>>j&1){int a=i/10,b=j/10,c=3-a-b; int v=abs(deg(N,i,b)-t[0])+abs(deg(N,i,c)-t[1])+abs(deg(N,j,a)-t[2])+abs(deg(N,j,c)-t[3]); best=min(best,v);} return best;}
void classes(const G&N,set<K>&s){for(int i=0;i<30;i++) for(int j=0;j<30;j++) if(N[i]>>j&1){int a=i/10,b=j/10,c=3-a-b; s.insert(K{deg(N,i,b),deg(N,i,c),deg(N,j,a),deg(N,j,c)});}}
int main(int n,char**v){rng.seed(atoi(v[4])); for(int i=0;i<30;i++) for(int j=i+1;j<30;j++) if(i/10!=j/10) P.push_back({i,j});
  vector<G> pool; FILE*f=fopen(v[1],"r"); G g; while(true){bool ok=true; for(int i=0;i<30;i++) if(fscanf(f,"%x",&g[i])!=1) ok=false; if(!ok) break; if(good(g)) pool.push_back(g);} fclose(f); fprintf(stderr,"start graphs %zu\n",pool.size());
  vector<K> want; f=fopen(v[2],"r"); K k; while(fscanf(f,"%d %d %d %d",&k[0],&k[1],&k[2],&k[3])==4) want.push_back(k); fclose(f);
  set<K> cov; vector<G> out; auto t0=chrono::steady_clock::now(); double T=atof(v[3]); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}; long steps=0,acc=0; vector<int> fails(want.size(),0);
  while(el()<T){ int bi=-1; for(size_t q=0;q<want.size();q++) if(!cov.count(want[q])&&(bi<0||fails[q]<fails[bi]||(fails[q]==fails[bi]&&rng()%2))) bi=q; if(bi<0) break; K t=want[bi]; fails[bi]++;
    G N=pool[rng()%pool.size()]; for(int r=0;r<20;r++){const G&M=pool[rng()%pool.size()]; if(dist(M,t)<dist(N,t)) N=M;} int D=dist(N,t);
    for(int s=0;s<6000&&D>0;s++){ steps++; G M=N; int m=1+rng()%3; for(int e=0;e<m;e++){auto q=P[rng()%P.size()]; int a=q.first,b=q.second; if(M[a]>>b&1){del(M,a,b);} else {u c=M[a]&M[b]; while(c){int l=__builtin_ctz(c); c&=c-1; if(rng()&1) del(M,a,l); else del(M,b,l);} add(M,a,b);}}
      complete(M); if(!good(M)) continue; int E=dist(M,t); if(E<=D||rng()%50==0){N=M;D=E;acc++;}}
    if(D==0){set<K> c; classes(N,c); size_t before=cov.size(); int nw=0; for(auto&q:want) if(c.count(q)&&!cov.count(q)) nw++; for(auto&q:c) cov.insert(q); if(nw){out.push_back(N);} pool.push_back(N);} }
  int c=0; for(auto&q:want) c+=cov.count(q); fprintf(stderr,"steps %ld accepted %ld graphs %zu edge classes %d of %zu, %.0fs\n",steps,acc,out.size(),c,want.size(),el()); for(auto&q:want) if(!cov.count(q)) fprintf(stderr,"(%d,%d)-(%d,%d) ",q[0],q[1],q[2],q[3]); fprintf(stderr,"\n");
  for(auto&N:out){for(int i=0;i<30;i++) printf("%x ",N[i]); printf("\n");}}
