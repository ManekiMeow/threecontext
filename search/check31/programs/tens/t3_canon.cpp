// own canonical form of 10x10 0-1 matrices under row and column permutations (individualization and refinement without any pruning),
// to show that the lists of regular pairs contain no class twice; |Aut| = number of leaves with the smallest matrix; mass again.
#include <bits/stdc++.h>
using namespace std; const int n=10; typedef unsigned long long u64; typedef unsigned __int128 u128;
int a[n][n]; typedef array<unsigned short,n> Mat; Mat best; long long cnt; bool have;
// colours: ints 0..2n-1 for the 2n vertices (rows 0..9, columns 10..19), rows always before columns; refined to a stable ordered partition
static bool adj(int x,int y){return x<n&&y>=n?a[x][y-n]:(x>=n&&y<n?a[y][x-n]:false);}
void refine(int*c){for(;;){vector<pair<vector<int>,int>> k(2*n);for(int x=0;x<2*n;x++){vector<int> v;for(int y=0;y<2*n;y++)if(adj(x,y))v.push_back(c[y]);sort(v.begin(),v.end());v.insert(v.begin(),c[x]);k[x]={v,x};}
    sort(k.begin(),k.end());int old=0,nw=0;{set<int> s(c,c+2*n);old=s.size();}int col=0;for(int i=0;i<2*n;i++){if(i&&k[i].first!=k[i-1].first){col=i;}c[k[i].second]=col;}{set<int> s(c,c+2*n);nw=s.size();}if(nw==old)return;}}
void go(int*c0){int c[2*n];memcpy(c,c0,sizeof c);refine(c);int cell=-1;map<int,int> sz;for(int x=0;x<2*n;x++)sz[c[x]]++;for(auto&p:sz)if(p.second>1){cell=p.first;break;}
  if(cell<0){Mat m;m.fill(0);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(a[i][j])m[c[i]]|=1<<(c[n+j]-n);if(!have||m<best){best=m;cnt=1;have=true;}else if(m==best)cnt++;return;}
  for(int x=0;x<2*n;x++)if(c[x]==cell){int d[2*n];for(int y=0;y<2*n;y++)d[y]=c[y]==cell&&y!=x?cell+1:c[y];go(d);}}
int main(int c,char**v){ifstream f(v[1]);int x;long long N=0,maxl=0;set<Mat> all;u128 mass=0;int K=atoi(v[2]);
  while(f>>x){int r[n];r[0]=x;for(int i=1;i<n;i++)f>>r[i];int cs[n]={0};for(int i=0;i<n;i++){int s=0;for(int j=0;j<n;j++){a[i][j]=r[i]>>j&1;s+=a[i][j];cs[j]+=a[i][j];}if(s!=K){puts("row sum");return 1;}}for(int j=0;j<n;j++)if(cs[j]!=K){puts("column sum");return 1;}
    have=false;cnt=0;int col[2*n];for(int i=0;i<2*n;i++)col[i]=i<n?0:n;go(col);N++;maxl=max(maxl,cnt);if(!all.insert(best).second){puts("DUPLICATE");return 1;}
    u128 F=(u128)3628800ULL*3628800ULL;if(F%cnt){puts("not divisible");return 1;}mass+=F/cnt;}
  string s;while(mass){s+=char('0'+(int)(mass%10));mass/=10;}reverse(s.begin(),s.end());printf("classes %lld pairwise different, largest group %lld, mass %s\n",N,maxl,s.c_str());}
