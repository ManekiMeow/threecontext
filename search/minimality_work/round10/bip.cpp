// maximise a linear functional of one-sided statistics over 10x10 bipartite graphs (annealing). usage: bip TABLE SEED SECS NOUT T0
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <chrono>
#include <set>
#include <string>
#include <algorithm>
using namespace std;
static double S[11][11][11],E[11][11],N[11][11];
struct G{int r[10],c[10];};
static double val(const G&g){int d[10],e[10];for(int i=0;i<10;i++){d[i]=__builtin_popcount(g.r[i]);e[i]=__builtin_popcount(g.c[i]);if(d[i]<1||d[i]>7||e[i]<1||e[i]>7)return -1e18;}
 double s=0;for(int i=0;i<10;i++){for(int j=i+1;j<10;j++){s+=S[d[i]][d[j]][__builtin_popcount(g.r[i]&g.r[j])]+S[e[i]][e[j]][__builtin_popcount(g.c[i]&g.c[j])];}
 for(int j=0;j<10;j++)s+=(g.r[i]>>j&1)?E[d[i]][e[j]]:N[d[i]][e[j]];}return s;}
static void flip(G&g,int i,int j){g.r[i]^=1<<j;g.c[j]^=1<<i;}
int main(int a,char**v){FILE*f=fopen(v[1],"r");char t;int p,q,b;double x;while(fscanf(f," %c %d %d %d %lf",&t,&p,&q,&b,&x)==5){if(t=='s')S[p][q][b]=S[q][p][b]=x;if(t=='e')E[p][q]=E[q][p]=x;if(t=='n')N[p][q]=N[q][p]=x;}fclose(f);
 mt19937_64 R(atoi(v[2]));double secs=atof(v[3]);int nout=atoi(v[4]);double T0=atof(v[5]);auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};uniform_real_distribution<double>U(0,1);
 vector<pair<double,G>>best;set<string>seen;long steps=0;
 while(el()<secs){G g;for(;;){for(int i=0;i<10;i++)g.r[i]=g.c[i]=0;double pr=.27+.12*U(R);for(int i=0;i<10;i++)for(int j=0;j<10;j++)if(U(R)<pr)flip(g,i,j);if(val(g)>-1e17)break;}
  double s=val(g),bs=s;G bg=g;int K=60000;for(int k=0;k<K;k++){steps++;double T=T0*pow(1e-3,(double)k/K);G h=g;int m=R()%3;int i=R()%10,j=R()%10;flip(h,i,j);if(m){int i2=(m==1)?i:R()%10,j2=R()%10;flip(h,i2,j2);if(m==2&&(R()&1))flip(h,i,j2);}double w=val(h);if(w>=s||U(R)<exp((w-s)/T)){s=w;g=h;if(s>bs+1e-12){bs=s;bg=g;}}}
  char key[64];sprintf(key,"%.9g",bs);if(seen.insert(key).second)best.push_back({bs,bg});}
 sort(best.begin(),best.end(),[](auto&a,auto&b){return a.first>b.first;});for(int k=0;k<(int)best.size()&&k<nout;k++){printf("%.12g",best[k].first);for(int i=0;i<10;i++)printf(" %d",best[k].second.r[i]);puts("");}fprintf(stderr,"steps %ld optima %zu\n",steps,best.size());}
