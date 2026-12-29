// Planted pair types: for each type (i, j and their neighbourhoods) build a maximal triangle-free (10,10,10) graph around it.
// input lines: id dest edge n00 n01 n02 n10 n11 n12 n20 n21 n22 ; output: id and 30 hex masks, or id -.   usage: plant TRIES SEED < types.txt
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <random>
#include <vector>
#include <algorithm>
using namespace std; typedef uint32_t u32; mt19937_64 rng;
static inline int cx(int v){return v/10;} static u32 mk[3];
static inline int pc(u32 x){return __builtin_popcount(x);}
long why[12]; int main(int c,char**a){ int tries=atoi(a[1]); rng.seed(atoi(a[2])); for(int t=0;t<3;t++) mk[t]=((1u<<10)-1)<<(10*t);
 int id,dest,edge,n[3][3];
 while(scanf("%d %d %d",&id,&dest,&edge)==3){ for(auto&r:n) for(int&x:r) if(scanf("%d",&x)!=1) return 1;
  int I=0,J=dest?10:1; bool done=false; u32 best[30];
  for(int t=0;t<tries&&!done;t++){ u32 N[30]={0}; auto add=[&](int x,int y){N[x]|=1u<<y;N[y]|=1u<<x;}; bool ok=true;
   if(edge) add(I,J);
   for(int q=0;q<3&&ok;q++){ vector<int> v; for(int y=10*q;y<10*q+10;y++) if(y!=I&&y!=J) v.push_back(y); shuffle(v.begin(),v.end(),rng); int k=n[q][0]+n[q][1]+n[q][2]; if(k>(int)v.size()){ok=false;break;} int z=0; for(int r=0;r<n[q][0];r++) add(I,v[z++]); for(int r=0;r<n[q][1];r++) add(J,v[z++]); for(int r=0;r<n[q][2];r++){add(I,v[z]);add(J,v[z]);z++;} }
   if(!ok) break;
   // needs: every non-neighbour y of i or j in another context gets a common neighbour
   vector<pair<int,int>> need; for(int v:{I,J}) for(int y=0;y<30;y++) if(cx(y)!=cx(v)&&y!=I&&y!=J&&!(N[v]>>y&1)) need.push_back({v,y}); shuffle(need.begin(),need.end(),rng);
   for(auto [v,y]:need){ if(N[v]&N[y]) continue; vector<int> w; u32 m=N[v]&mk[3-cx(v)-cx(y)]; for(u32 s=m;s;s&=s-1){int x=__builtin_ctz(s); if(x!=I&&x!=J&&!(N[x]&N[y])) w.push_back(x);} if(w.empty()){ok=false;why[0]++;break;} 
     // prefer w with small or large degree at random
     add(w[rng()%w.size()],y);} if(!ok) continue;
   // every event gets a neighbour in both other contexts
   { vector<pair<int,int>> z; for(int v=0;v<30;v++) for(int q=0;q<3;q++) if(q!=cx(v)&&v!=I&&v!=J) z.push_back({v,q}); shuffle(z.begin(),z.end(),rng);
     for(auto [v,q]:z){ if(N[v]&mk[q]) continue; int y[10],k=0,best0=-1; for(int x=10*q;x<10*q+10;x++) if(x!=I&&x!=J&&!(N[x]&N[v])) y[k++]=x; if(!k) continue; for(int r=0;r<k;r++) if(!(N[y[r]]&mk[cx(v)])&&(best0<0||rng()%2)) best0=y[r]; add(v,best0>=0&&rng()%4?best0:y[rng()%k]); } }
   vector<pair<double,pair<int,int>>> P; double s=vector<double>{0,.5,1,2,-1}[rng()%5]; double wt[30]; int e=1+rng()%3; for(double&x:wt){x=pow((rng()%1000)/1000.,e);} 
   for(int x=0;x<30;x++) for(int y=x+1;y<30;y++) if(cx(x)!=cx(y)&&x!=I&&x!=J&&y!=I&&y!=J&&!(N[x]>>y&1)) P.push_back({(rng()%1000)/1000.-s*(wt[x]+wt[y])*((rng()%1000)/1000.),{x,y}}); sort(P.begin(),P.end());
   for(auto&p:P){int x=p.second.first,y=p.second.second; if(!(N[x]&N[y])) add(x,y);}
   // checks: maximal also at i,j ; degrees >=1, sum<=10, max>=2 ; no twins ; Elem.possible for all pairs
   for(int v:{I,J}) for(int y=0;y<30&&ok;y++) if(cx(y)!=cx(v)&&!(N[v]>>y&1)&&!(N[v]&N[y])) ok=false; if(!ok){why[1]++;continue;}
   int d[30][3]; for(int v=0;v<30&&ok;v++){ int o[2],k=0; for(int q=0;q<3;q++){d[v][q]=pc(N[v]&mk[q]); if(q!=cx(v)) o[k++]=d[v][q];} if(min(o[0],o[1])<1){ok=false;why[2]++;} else if(o[0]+o[1]>10){ok=false;why[3]++;} else if(max(o[0],o[1])<2){ok=false;why[4]++;} } if(!ok) continue;
   for(int x=0;x<30&&ok;x++) for(int y=x+1;y<30&&ok;y++){ if(cx(x)==cx(y)){ if(N[x]==N[y]){ok=false;break;} int q1=(cx(x)+1)%3,q2=(cx(x)+2)%3; if(min(d[x][q1],d[x][q2])==1&&min(d[y][q1],d[y][q2])==1){ok=false;break;}
       for(int r=0;r<2;r++){int A=r?q2:q1,B=r?q1:q2; u32 xb=N[x]&mk[A],yb=N[y]&mk[A]; int un=pc(xb|yb); if((xb&~yb)==0&&(yb&~xb)==0){ok=false;break;} int z=pc(N[x]&N[y]&mk[B]); if(un<2||z>10-un){ok=false;break;} } }
     else if(N[x]>>y&1){ if(d[x][cx(y)]==1&&d[y][cx(x)]==1) ok=false; }
     else { int m=pc(N[x]&N[y]); if(!m||m>10-max(d[x][cx(y)],d[y][cx(x)])) ok=false; } }
   if(!ok){why[5]++;continue;}
   // pair graphs connected
   for(int A=0;A<3&&ok;A++) for(int B=0;B<A&&ok;B++){ u32 s=1u<<(10*A),o=0; while(s!=o){o=s; for(u32 z=s;z;z&=z-1) s|=N[__builtin_ctz(z)]&(mk[A]|mk[B]);} if(pc(s)<20){ ok=false; why[6]++;} }
   if(ok){done=true; for(int v=0;v<30;v++) best[v]=N[v];} }
  printf("%d",id); if(done) for(int v=0;v<30;v++) printf(" %x",best[v]); else printf(" -"); printf("\n"); fflush(stdout); fprintf(stderr,"%d %s need %ld maximal %ld degree0 %ld sum>10 %ld 11 %ld pairs %ld connected %ld\n",id,done?"found":"-",why[0],why[1],why[2],why[3],why[4],why[5],why[6]); for(long&x:why)x=0; } }
