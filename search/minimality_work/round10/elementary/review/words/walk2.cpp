// Random walk on maximal triangle-free (10,10,10) graphs that satisfy the conditions of the model (no twins, at most one leaf per context, no isolated pair of leaves,
// degree sums at most 10, connected pair graphs). Aim: every pair type of the model (same context, or edge) occurs in one of the graphs written.
// usage: walk2 START.txt TARGETS.txt SECONDS SEED > graphs   START: one graph per line, 30 hexadecimal numbers (neighbour masks); TARGETS: see targets.py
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
typedef array<int,8> K;
template<class Fn> void each(const G&N,Fn fn){for(int i=0;i<30;i++){int a=i/10; for(int t=1;t<3;t++){int b=(a+t)%3,c=3-a-b; int d0=deg(N,i,b),d1=deg(N,i,c);
  for(int j=10*a;j<10*a+10;j++) if(j!=i) fn(K{0,0,d0,d1,deg(N,j,b),deg(N,j,c),pc(N[i]&N[j]&MASK[b]),pc(N[i]&N[j]&MASK[c])});
  for(int j=10*b;j<10*b+10;j++) if(N[i]>>j&1) fn(K{1,1,d0,d1,deg(N,j,a),deg(N,j,c),0,0});}}}
int dist(const G&N,const K&t){int best=99; each(N,[&](const K&k){if(k[0]!=t[0]||k[1]!=t[1]) return; int v=0; for(int x=2;x<8;x++) v+=abs(k[x]-t[x]); if(v<best) best=v;}); return best;}
int main(int n,char**v){rng.seed(atoi(v[4])); for(int i=0;i<30;i++) for(int j=i+1;j<30;j++) if(i/10!=j/10) P.push_back({i,j});
  vector<G> pool; FILE*f=fopen(v[1],"r"); G g; while(true){bool ok=true; for(int i=0;i<30;i++) if(fscanf(f,"%x",&g[i])!=1) ok=false; if(!ok) break; if(good(g)) pool.push_back(g);} fclose(f);
  vector<K> want; f=fopen(v[2],"r"); K k; while(true){bool ok=true; for(int i=0;i<8;i++) if(fscanf(f,"%d",&k[i])!=1) ok=false; if(!ok) break; want.push_back(k);} fclose(f);
  set<K> cov; vector<G> out; auto t0=chrono::steady_clock::now(); double T=atof(v[3]); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}; long steps=0; vector<int> fails(want.size(),0);
  int start=atoi(v[5]); for(int i=0;i<start&&i<(int)pool.size();i++){size_t b=cov.size(); each(pool[i],[&](const K&k){cov.insert(k);}); if(cov.size()>b) out.push_back(pool[i]);}
  while(el()<T){ vector<int> c; int m=1<<30; for(size_t q=0;q<want.size();q++) if(!cov.count(want[q])){if(fails[q]<m){m=fails[q];c.clear();} if(fails[q]==m) c.push_back(q);} if(c.empty()) break; int bi=c[rng()%c.size()]; K t=want[bi]; fails[bi]++;
    G N=pool[rng()%pool.size()]; for(int r=0;r<20;r++){const G&M=pool[rng()%pool.size()]; if(dist(M,t)<dist(N,t)) N=M;} int D=dist(N,t);
    for(int s=0;s<1500*(1+m)&&D>0;s++){ steps++; G M=N; int m=1+rng()%3; for(int e=0;e<m;e++){auto q=P[rng()%P.size()]; int a=q.first,b=q.second; if(M[a]>>b&1){del(M,a,b);} else {u c=M[a]&M[b]; while(c){int l=__builtin_ctz(c); c&=c-1; if(rng()&1) del(M,a,l); else del(M,b,l);} add(M,a,b);}}
      complete(M); if(!good(M)) continue; int E=dist(M,t); if(E<=D||rng()%50==0){N=M;D=E;}}
    if(D==0){each(N,[&](const K&k){cov.insert(k);}); out.push_back(N); pool.push_back(N);} }
  int c=0,c0=0,w0=0; for(auto&q:want){c+=cov.count(q); if(!q[0]){w0++; c0+=cov.count(q);}} fprintf(stderr,"steps %ld graphs %zu types %d of %zu, same context %d of %d, %.0fs\n",steps,out.size(),c,want.size(),c0,w0,el());
  for(auto&N:out){for(int i=0;i<30;i++) printf("%x ",N[i]); printf("\n");}}
