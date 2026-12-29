// Own generator: maximal triangle-free tripartite graphs on 10+10+10 events with a planted pair of a given type.
// usage: plant TARGETS STEPS SEED SECONDS SKIP > GRAPHS      TARGETS: lines "id t edge  l0 r0 m0 l1 r1 m1 l2 r2 m2"
// SKIP=1: a target whose type has occurred in an earlier graph is skipped (types are compared up to exchange of roles and names).
// A graph is accepted if penalty()==0:
//   maximal (every nonadjacent pair of different contexts has a common neighbour), triangle-free by construction;
//   every s events of a context see more than s events of any other for 2<=s<=8, at least s for s=1,9, ten for s=10;
//   no two events of a context with the same neighbours; at most one leaf per context; no two leaves that are each other's only neighbour.
// Output: thirty hexadecimal neighbour masks and the id of the target.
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
static int need(int s){return s==1||s>=9?s:s+1;}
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
  FILE*f=fopen(v[1],"r"); long steps=atol(v[2]); rng.seed(atoi(v[3])); double T=atof(v[4]); int skip=atoi(v[5]); auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  for(int a=0;a<30;a++)for(int b=a+1;b<30;b++)if(a/10!=b/10)P.push_back({a,b});
  vector<int> ord(P.size()); for(size_t i=0;i<ord.size();i++)ord[i]=i;
  vector<array<int,12>> Q; array<int,12> q; while(true){bool ok=true; for(int i=0;i<12;i++)if(fscanf(f,"%d",&q[i])!=1)ok=false; if(!ok)break; Q.push_back(q);}
  set<Key> seen; long found=0,tried=0,skipped=0; int pass=0;
  size_t at=0;
  for(;at<Q.size()&&el()<T;at++){
    auto&w=Q[at]; int t=w[1],e=w[2]; array<array<int,3>,3>n; for(int a=0;a<3;a++)for(int k=0;k<3;k++)n[a][k]=w[3+3*a+k];
    if(skip&&seen.count(canon(t,e,n))){skipped++;continue;} tried++;
    int i=0,j=t?10:1; memset(fixedE,0,sizeof fixedE); memset(forb,0,sizeof forb); u ni=0,nj=0;
    for(int a=0;a<3;a++){int y=10*a; auto next=[&]{while(y==i||y==j)y++; return y++;}; for(int k=0;k<n[a][0];k++)ni|=1u<<next(); for(int k=0;k<n[a][1];k++)nj|=1u<<next(); for(int k=0;k<n[a][2];k++){int z=next(); ni|=1u<<z; nj|=1u<<z;}}
    if(e){ni|=1u<<j; nj|=1u<<i;}
    for(int y=0;y<30;y++){if(ni>>y&1){fixedE[i]|=1u<<y;fixedE[y]|=1u<<i;} else if(y/10!=0){forb[i]|=1u<<y;forb[y]|=1u<<i;} if(nj>>y&1){fixedE[j]|=1u<<y;fixedE[y]|=1u<<j;} else if(y/10!=j/10){forb[j]|=1u<<y;forb[y]|=1u<<j;}}
    G g; bool tri=false; for(int y=0;y<30;y++)g[y]=fixedE[y]; for(auto&p:P)if(g[p.first]>>p.second&1&&g[p.first]&g[p.second])tri=true; if(tri){fprintf(stderr,"triangle in target %d\n",w[0]);continue;}
    shuffle(ord.begin(),ord.end(),rng); complete(g,ord); double pen=penalty(g),best=pen; double temp=1.0; long k=0;
    for(;k<steps&&pen>0;k++){
      temp=1.2*(1-double(k)/steps)+.15; G h=g; int m=1+R(3);
      while(m--){int z=R(P.size()),a=P[z].first,b=P[z].second; if(h[a]>>b&1){if(fixedE[a]>>b&1)continue; h[a]&=~(1u<<b); h[b]&=~(1u<<a);}
        else if(!(forb[a]>>b&1)){u cm=h[a]&h[b]; bool ok=true; G h2=h; while(cm){int y=__builtin_ctz(cm); cm&=cm-1; bool fa=fixedE[a]>>y&1,fb=fixedE[b]>>y&1; if(fa&&fb){ok=false;break;} int x=fa?b:fb?a:(R(2)?a:b); h2[x]&=~(1u<<y); h2[y]&=~(1u<<x);} if(ok){h=h2; h[a]|=1u<<b; h[b]|=1u<<a;}}}
      for(int s=0;s<40;s++)swap(ord[R(ord.size())],ord[R(ord.size())]);
      complete(h,ord); double p=penalty(h); if(p<=pen||exp((pen-p)/temp)>rng()/4294967296.0){g=h;pen=p;} best=min(best,pen);}
    if(pen==0){found++; types(g,seen); for(int y=0;y<30;y++)printf("%x ",g[y]); printf("%d\n",w[0]); fflush(stdout);} else fprintf(stderr,"open %d penalty %g\n",w[0],best);
  }
  fprintf(stderr,"targets %zu reached %zu tried %ld found %ld skipped %ld types seen %zu time %.0f\n",Q.size(),at,tried,found,skipped,seen.size(),el());
}
