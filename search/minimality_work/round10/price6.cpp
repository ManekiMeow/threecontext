// Maximise a linear functional of degree-type and common-neighbour counts over maximal triangle-free graphs on 10+10+10 events whose pair profiles are allowed.
// usage: price TABLES STARTS SEED SECONDS LIMIT > graphs above the bound
#include <bits/stdc++.h>
using namespace std; typedef unsigned short M;
static double T[11][11],S[11][11],N[11],Ed,bound,QW=0,QT=0; static vector<bool> same(1000000,false),cross_(200000,false); static bool strict=true;
struct G{ M n[30][3]; };
static inline int pc(unsigned x){return __builtin_popcount(x);}
static mt19937_64 rng; static inline unsigned rnd(unsigned k){return (unsigned)((rng()>>32)*(uint64_t)k>>32);} static inline double uni(){return (rng()>>11)*0x1.0p-53;}
static inline void flip(G&g,int a,int b){g.n[a][b/10]^=1<<(b%10);g.n[b][a/10]^=1<<(a%10);}
static inline bool edge(const G&g,int a,int b){return g.n[a][b/10]>>(b%10)&1;}
static void complete(G&g){ // random maximal completion, small degrees first
  while(true){ int best=-1,ba=0,bb=0; double bv=1e9;
    for(int a=0;a<20;a++){int A=a/10; for(int B=A+1;B<3;B++){int C=3-A-B; unsigned free=(~g.n[a][B])&1023; while(free){int j=__builtin_ctz(free);free&=free-1;int b=10*B+j; if(g.n[a][C]&g.n[b][C])continue;
      int da=pc(g.n[a][0])+pc(g.n[a][1])+pc(g.n[a][2]),db=pc(g.n[b][0])+pc(g.n[b][1])+pc(g.n[b][2]); double v=max(da,db)+2*uni(); if(v<bv){bv=v;best=1;ba=a;bb=b;}}}}
    if(best<0)return; flip(g,ba,bb);} }
static int WL=0,WH=300,IM=135; static uint64_t H; static uint64_t zt[11][11],zs[11][11],zn[11];
static double value(const G&g){ double f=0; H=0; int EE=0,irr=0;
  for(int v=0;v<30;v++){int X=v/10,Y=(X+1)%3,Z=(X+2)%3; if(Y>Z)swap(Y,Z); int a=pc(g.n[v][Y]),b=pc(g.n[v][Z]); if(a>b)swap(a,b); f+=T[a][b]; H+=zt[a][b];}
  for(int X=0;X<3;X++){int Y=X==0?1:0,Z=X==2?1:2; for(int i=10*X;i<10*X+10;i++)for(int j=i+1;j<10*X+10;j++){unsigned x=g.n[i][Y],u=g.n[j][Y],y=g.n[i][Z],w=g.n[j][Z]; int b=pc(x&u),c=pc(y&w);
      if(strict){int k=pc(x&~u)*100000+pc(u&~x)*10000+b*1000+pc(y&~w)*100+pc(w&~y)*10+c; if(!same[k])return -1e18;}
      if(b>c)swap(b,c); f+=S[b][c]; H+=zs[b][c]; irr+=c>1||b+c==0;} if(irr>IM)return -1e18;
    for(int Q=X+1;Q<3;Q++){int R=3-X-Q; for(int i=10*X;i<10*X+10;i++)for(int j=10*Q;j<10*Q+10;j++){int e=g.n[i][Q]>>(j-10*Q)&1; unsigned y=g.n[i][R],w=g.n[j][R]; int m=pc(y&w);
      if(strict){int k=e*100000+(pc(g.n[j][X])-e)*10000+(pc(g.n[i][Q])-e)*1000+pc(y&~w)*100+pc(w&~y)*10+m; if(!cross_[k])return -1e18;}
      if(e){f+=Ed;EE++;} else{f+=N[m]; H+=zn[m];}}}}
  {int o=EE<WL?WL-EE:EE>WH?EE-WH:0; f-=QW*o*o;} return f; }
int main(int argc,char**argv){ ifstream in(argv[1]); string w; int k; mt19937_64 z(12345); for(auto&r:zt)for(auto&x:r)x=z(); for(auto&r:zs)for(auto&x:r)x=z(); for(auto&x:zn)x=z();
  while(in>>w){ if(w=="I"){double x; in>>IM>>x; continue;}  if(w=="T"){int a,b;double v;in>>a>>b>>v;T[a][b]=v;} else if(w=="S"){int a,b;double v;in>>a>>b>>v;S[a][b]=v;} else if(w=="N"){int m;double v;in>>m>>v;N[m]=v;} else if(w=="E")in>>Ed; else if(w=="B")in>>bound; else if(w=="Q")in>>QW>>WL>>WH; else if(w=="L")in>>strict; else if(w=="s"){in>>k;same[k]=true;} else if(w=="c"){in>>k;cross_[k]=true;} }
  vector<G> st; {ifstream is(argv[2]); string l; while(getline(is,l)){istringstream s(l);G g;bool ok=true;for(int v=0;v<30;v++)for(int x=0;x<3;x++){unsigned q;if(!(s>>q))ok=false;g.n[v][x]=q;} if(ok)st.push_back(g);} }
  rng.seed(stoull(argv[3])); double secs=atof(argv[4]); int limit=atoi(argv[5]); double scale=argc>6?atof(argv[6]):1.; auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  unordered_map<uint64_t,pair<double,G>> found; uint64_t steps=0,allowed=0; double top=-1e18; G tg=st[0]; size_t n0=st.size();
  for(auto&g:st){double v=value(g); if(v>top){top=v;tg=g;}}
  while(el()<secs){ G g=st[rnd(st.size())]; double s=value(g); if(s<-1e17&&strict){continue;} double T0=scale*pow(10.,uni()*2-0.5); int L=20000<<rnd(4);
    for(int q=0;q<L;q++){ if((q&1023)==0&&el()>secs)break; double Tm=T0*(1-(double)q/L)+1e-9*scale; G h=g; steps++; double u=uni();
      if(u<.45){int c=1+(uni()<.35)+(uni()<.15); while(c--){int a=rnd(30);unsigned m1=g.n[a][0]|g.n[a][1]<<10|g.n[a][2]<<20; int d=pc(m1); if(!d)continue; int r=rnd(d); while(r--)m1&=m1-1; int b=__builtin_ctz(m1); if(edge(h,a,b))flip(h,a,b);} }
      else if(u<.9){int a=rnd(30),b=rnd(30); if(a/10==b/10)continue; if(edge(h,a,b))continue; int t=3-a/10-b/10; unsigned m1=h.n[a][t]&h.n[b][t]; while(m1){int j=__builtin_ctz(m1);m1&=m1-1; flip(h,(rng()&1)?a:b,10*t+j);} flip(h,a,b);}
      else{ // move one neighbour of a from b to b2
        int a=rnd(30); int x=(a/10+1+rnd(2))%3; unsigned m1=h.n[a][x]; if(!m1)continue; int d=pc(m1),r=rnd(d); while(r--)m1&=m1-1; int b=10*x+__builtin_ctz(m1),b2=10*x+rnd(10); if(edge(h,a,b2))continue; flip(h,a,b); int t=3-a/10-x; unsigned m2=h.n[a][t]&h.n[b2][t]; while(m2){int j=__builtin_ctz(m2);m2&=m2-1; flip(h,(rng()&1)?a:b2,10*t+j);} flip(h,a,b2);}
      complete(h); double v=value(h); if(v<-1e17)continue; allowed++;
      if(v>bound){ if(found.size()<200000&&!found.count(H))found[H]={v,h}; } if(v>top){top=v;tg=h;}
      if(v>=s||uni()<exp((v-s)/Tm)){g=h;s=v;} }
    if(st.size()<n0+3000)st.push_back(g); else st[n0+rnd(3000)]=g; }
  vector<pair<double,G>> o; for(auto&p:found)o.push_back(p.second); sort(o.begin(),o.end(),[](auto&a,auto&b){return a.first>b.first;}); fprintf(stderr,"steps %llu allowed %llu best %.9g bound %.9g above %zu\n",(unsigned long long)steps,(unsigned long long)allowed,top,bound,o.size());
  if(o.empty())o.push_back({top,tg}); for(size_t i=0;i<o.size()&&i<(size_t)limit;i++){printf("%.12g",o[i].first);for(int v=0;v<30;v++)for(int x=0;x<3;x++)printf(" %u",o[i].second.n[v][x]);puts("");} }
