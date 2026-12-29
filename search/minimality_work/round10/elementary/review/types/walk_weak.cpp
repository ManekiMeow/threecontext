// As walk.cpp, but without strict expansion (s events see at least s): tests Elem.possible, i.e. the 4,924 types of the model.
// Walk through valid graphs without a planted pair: random moves, accepted by penalty plus a random linear bias of the degrees
// that is renewed regularly, so that extreme degree patterns are visited. Every type of every valid graph on the way is recorded; graphs with a new type are written.
// usage: walk SEED SECONDS > GRAPHS
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <set>
#include <random>
#include <algorithm>
#include <chrono>
using namespace std; typedef unsigned u; typedef array<u,30> G; typedef array<int,11> Key;
static mt19937 rng; static int pc(u x){return __builtin_popcount(x);} static u R(u n){return rng()%n;}
static u fixedE[30],forb[30]; static vector<pair<int,int>> P;
static void complete(G&g,const vector<int>&ord){for(int k:ord){int a=P[k].first,b=P[k].second; if(g[a]>>b&1||g[a]&g[b]||forb[a]>>b&1)continue; g[a]|=1u<<b; g[b]|=1u<<a;}}
static int need(int s){return s;}   // only perfect matchings, no strictness
static double penalty(const G&g){
  double t=0;
  for(auto&e:P){int a=e.first,b=e.second; if(!(g[a]>>b&1)&&!(g[a]&g[b]))t+=3;}
  for(int a=0;a<3;a++)for(int b=0;b<3;b++)if(a!=b){static int U[1024]; U[0]=0; int worst[11]={0};
    for(int s=1;s<1024;s++){int l=__builtin_ctz(s); U[s]=U[s&(s-1)]|(g[10*a+l]>>(10*b)&1023); int k=pc(s),v=need(k)-pc(U[s]); if(v>worst[k])worst[k]=v;}
    for(int k=1;k<11;k++)t+=worst[k];
    for(int i=0;i<10;i++)for(int j=0;j<i;j++)if(((g[10*a+i]^g[10*a+j])>>(10*b)&1023)==0)t+=1;}
  for(int a=0;a<3;a++){int n=0; for(int i=10*a;i<10*a+10;i++){bool lf=false; for(int b=0;b<3;b++)if(b!=a){u m=g[i]>>(10*b)&1023; if(pc(m)==1){lf=true; int y=10*b+__builtin_ctz(m); if(pc(g[y]>>(10*a)&1023)==1)t+=1;}} n+=lf;} if(n>1)t+=n-1;}
  return t;}
static Key canon(int t,int e,array<array<int,3>,3> n){Key best; bool first=true;
  for(int f=0;f<2;f++)for(int x=0;x<(t?1:2);x++){auto m=n; if(x)swap(m[1],m[2]); if(f){for(auto&c:m)swap(c[0],c[1]); if(t)swap(m[0],m[1]);} Key k; k[0]=t;k[1]=e; for(int a=0;a<3;a++)for(int c=0;c<3;c++)k[2+3*a+c]=m[a][c]; if(first||k<best){best=k;first=false;}}
  return best;}
static void types(const G&g,set<Key>&S){for(int i=0;i<30;i++)for(int j=0;j<30;j++)if(i!=j){int A=i/10,B=j/10,t=A!=B; for(int o=0;o<(t?1:2);o++){int c1=t?B:(A+1+o)%3,c2=3-A-c1; int cs[3]={A,c1,c2}; array<array<int,3>,3>n; for(int a=0;a<3;a++){u M=1023u<<(10*cs[a]),x=g[i]&M&~(1u<<j),y=g[j]&M&~(1u<<i); n[a]={pc(x&~y),pc(y&~x),pc(x&y)};} S.insert(canon(t,g[i]>>j&1,n));}}}

int main(int c,char**v){
  rng.seed(atoi(v[1])); double T=atof(v[2]); auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  for(int a=0;a<30;a++)for(int b=a+1;b<30;b++)if(a/10!=b/10)P.push_back({a,b});
  memset(fixedE,0,sizeof fixedE); memset(forb,0,sizeof forb); vector<int> ord(P.size()); for(size_t i=0;i<ord.size();i++)ord[i]=i;
  set<Key> seen; long n=0,valid=0,wrote=0; normal_distribution<double> nd; uniform_real_distribution<double> ud;
  while(el()<T){
    G g; g.fill(0); shuffle(ord.begin(),ord.end(),rng); complete(g,ord); double w[30][3],amp=ud(rng)*1.5; auto draw=[&]{for(auto&r:w)for(double&x:r)x=ud(rng)<.3?amp*nd(rng):0;}; draw();
    auto bias=[&](const G&h){double t=0; for(int i=0;i<30;i++)for(int b=0;b<3;b++)t-=w[i][b]*pc(h[i]>>(10*b)&1023); return t;};
    double pen=penalty(g),val=1.5*pen+bias(g); long steps=60000; for(long k=0;k<steps&&(k&255||el()<T);k++){ if(k%6000==5999){draw(); val=1.5*pen+bias(g);} double temp=k<10000?1.4*(1-k/10000.)+.35:.35; n++;
      G h=g; int m=1+R(3);
      while(m--){int z=R(P.size()),a=P[z].first,b=P[z].second; if(h[a]>>b&1){h[a]&=~(1u<<b); h[b]&=~(1u<<a);}
        else {u cm=h[a]&h[b]; while(cm){int y=__builtin_ctz(cm); cm&=cm-1; int x=R(2)?a:b; h[x]&=~(1u<<y); h[y]&=~(1u<<x);} h[a]|=1u<<b; h[b]|=1u<<a;}}
      for(int s=0;s<40;s++)swap(ord[R(ord.size())],ord[R(ord.size())]);
      complete(h,ord); double p=penalty(h),q=1.5*p+bias(h); if(q<=val||exp((val-q)/temp)>ud(rng)){g=h;pen=p;val=q; if(p==0){valid++; size_t a=seen.size(); types(g,seen); if(seen.size()>a){wrote++; for(int y=0;y<30;y++)printf("%x ",g[y]); printf("%zu\n",seen.size());}}}
    }
  }
  fprintf(stderr,"steps %ld valid graphs %ld written %ld types %zu time %.0f\n",n,valid,wrote,seen.size(),el());
}
