// Random walk through the maximal triangle-free (10,10,10) graphs all of whose pair types occur in the model, keeping every graph that shows a pair type not seen before.
// usage: novel types.txt START.txt OUT.txt SECONDS SEED     START/OUT: one graph per line, thirty hexadecimal neighbourhood masks (30 bits)
#include <bits/stdc++.h>
using namespace std; typedef uint32_t u; typedef unsigned long long U; const u T=1023;
static mt19937_64 rng; unordered_map<U,int> type; vector<char> seen,keep; int orbits=0;
inline int pc(u x){return __builtin_popcount(x);} inline u part(u m,int c){return m>>(10*c)&T;}
U code(int dest,int edge,const int*c){U k=dest*2+edge; for(int i=0;i<9;i++)k=k*11+c[i]; return k;}
bool types(const u*N,vector<int>&out){ // orbits of all pairs; false if some type is not in the model
  out.clear(); for(int i=0;i<30;i++)for(int j=0;j<30;j++){ if(i==j)continue; int A=i/10,B=j/10; int ed=N[i]>>j&1;
    for(int t=0;t<3;t++){ int o[3]; if(A==B){ if(t==A)continue; o[0]=A;o[1]=t;o[2]=3-A-t; } else { if(t)break; o[0]=A;o[1]=B;o[2]=3-A-B; }
      int c[9]; for(int q=0;q<3;q++){ u x=part(N[i]&~(1u<<j),o[q]),y=part(N[j]&~(1u<<i),o[q]); c[3*q]=pc(x&~y); c[3*q+1]=pc(y&~x); c[3*q+2]=pc(x&y);} 
      auto it=type.find(code(A!=B,ed,c)); if(it==type.end())return false; out.push_back(it->second);} }
  return true; }
bool conn(const u*N){ for(int A=0;A<3;A++)for(int B=0;B<A;B++){ u s=1u<<(10*A),old=0,m=(T<<(10*A))|(T<<(10*B)); while(s!=old){u f=s&~old; old=s; while(f){int v=__builtin_ctz(f); f&=f-1; s|=N[v]&m;}} if(pc(s)<20)return false;} return true; }
int main(int argc,char**argv){ ifstream f(argv[1]); int o,d,e,c[9],k; while(f>>o>>d>>e){for(int i=0;i<9;i++)f>>c[i]; f>>k; type[code(d,e,c)]=o; if(o>=orbits){orbits=o+1; keep.resize(orbits);} keep[o]=k;} seen.assign(orbits,0);
  double sec=atof(argv[4]); rng.seed(atoi(argv[5])); vector<array<u,30>> pool; { ifstream g(argv[2]); string l; while(getline(g,l)){ istringstream s(l); array<u,30> a; string w; for(int i=0;i<30;i++){s>>w; a[i]=stoul(w,0,16);} pool.push_back(a);} }
  vector<pair<int,int>> P; for(int i=0;i<30;i++)for(int j=i+1;j<30;j++)if(i/10!=j/10)P.push_back({i,j}); ofstream g(argv[3]); vector<int> ty; long steps=0,ok=0; int cover=0,saved=0; auto t0=chrono::steady_clock::now();
  auto save=[&](const u*N){ for(int i=0;i<30;i++)g<<hex<<N[i]<<(i<29?' ':'\n'); g<<dec; saved++; };
  for(auto&a:pool){ if(!types(a.data(),ty)||!conn(a.data()))continue; int nw=0; for(int x:ty)if(!seen[x]){seen[x]=1;nw++;} if(nw){cover+=nw; save(a.data());} }
  array<u,30> cur=pool[rng()%pool.size()]; int stay=0; bool allowed0=true; vector<double> w(30); vector<pair<double,int>> ord(P.size());
  while(true){ if(steps%512==0&&chrono::duration<double>(chrono::steady_clock::now()-t0).count()>sec)break; steps++;
    if(++stay>4000){ cur=pool[(rng()%3)?pool.size()-1-rng()%min<size_t>(pool.size(),200):rng()%pool.size()]; stay=0; }
    array<u,30> n=cur; int r=rng()%10; 
    if(r<6){ int m=1+rng()%8; for(int q=0;q<m;q++){ int v=rng()%30; u nb=n[v]; if(!nb)continue; int s=rng()%pc(nb); while(s--)nb&=nb-1; int y=__builtin_ctz(nb); n[v]&=~(1u<<y); n[y]&=~(1u<<v);} }
    else { int v=rng()%30; u nb=n[v]; while(nb){int y=__builtin_ctz(nb); nb&=nb-1; n[y]&=~(1u<<v);} n[v]=0; if(r==9){ // new vertex neighbourhood of a prescribed kind: remove the edges in the way
        int B=(v/10+1+rng()%2)%3,C=3-v/10-B; int a=1+rng()%9,b=1+rng()%(10-a); vector<int> x(10),y(10); iota(x.begin(),x.end(),10*B); iota(y.begin(),y.end(),10*C); shuffle(x.begin(),x.end(),rng); shuffle(y.begin(),y.end(),rng); u mx=0,my=0; for(int q=0;q<a;q++)mx|=1u<<x[q]; for(int q=0;q<b;q++)my|=1u<<y[q];
        for(int q=0;q<a;q++){ u z=n[x[q]]&my; n[x[q]]&=~my; while(z){int yy=__builtin_ctz(z); z&=z-1; n[yy]&=~(1u<<x[q]);} n[x[q]]|=1u<<v; } for(int q=0;q<b;q++)n[y[q]]|=1u<<v; n[v]=mx|my; } }
    double s=(rng()%4)*.5; for(auto&z:w)z=(rng()>>11)*0x1p-53; for(size_t q=0;q<P.size();q++)ord[q]={(rng()>>11)*0x1p-53-s*(w[P[q].first]+w[P[q].second]),(int)q}; sort(ord.begin(),ord.end());
    for(auto&z:ord){auto[i,j]=P[z.second]; if(!(n[i]>>j&1)&&!(n[i]&n[j])){n[i]|=1u<<j;n[j]|=1u<<i;}}
    if(!types(n.data(),ty)||!conn(n.data()))continue; ok++; int nw=0; for(int x:ty)if(!seen[x]){seen[x]=1;nw++;} if(nw){cover+=nw; save(n.data()); pool.push_back(n); cur=n; stay=0;} else if(rng()%2)cur=n; }
  int kc=0,kt=0; for(int i=0;i<orbits;i++){kt+=keep[i];kc+=keep[i]&&seen[i];} printf("steps %ld usable %ld saved %d pair types seen %d of %d, of the kept ones %d of %d\n",steps,ok,saved,cover,orbits,kc,kt); }
