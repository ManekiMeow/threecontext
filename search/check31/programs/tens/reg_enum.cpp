// all k-regular bipartite graphs on 10+10 vertices with distinct rows and distinct columns, up to isomorphism (rows, columns permuted separately)
// optional bound on the number of exceptional row pairs (codegree 0 or 3) for k=4
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128;
static inline u64 mix(u64 x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
const int n=10; bool getenv_tw=false;
struct Mat{int r; unsigned short a[10];};
struct Canon{
  int r; const unsigned short*a; unsigned short colrows[10]; u128 best; bool has;
  void refine(u64*cc,u64*rc){
    int cells=0;{u64 t[10];memcpy(t,cc,sizeof t);sort(t,t+n);cells=unique(t,t+n)-t;}
    for(int it=0;it<20;it++){
      for(int i=0;i<r;i++){u64 s=0;for(unsigned m=a[i];m;m&=m-1){int j=__builtin_ctz(m);s+=mix(cc[j]*0x9e3779b97f4a7c15ULL+17);}rc[i]=mix(s+rc[i]*31);}
      u64 nc[10];
      for(int j=0;j<n;j++){u64 s=0;for(unsigned m=colrows[j];m;m&=m-1){int i=__builtin_ctz(m);s+=mix(rc[i]^0x1234567);}nc[j]=mix(s*3+cc[j]*0x9e3779b97f4a7c15ULL);}
      memcpy(cc,nc,sizeof nc);
      u64 t[10];memcpy(t,cc,sizeof t);sort(t,t+n);int c2=unique(t,t+n)-t;
      if(c2==cells)break;cells=c2; if(cells==n)break;
    }
  }
  void rec(u64*cc,u64*rc){
    // order columns by colour
    int ord[10];iota(ord,ord+n,0);sort(ord,ord+n,[&](int x,int y){return cc[x]<cc[y];});
    // find a cell containing non twins
    int bs=0,bl=99;
    for(int i=0;i<n;){int j=i;while(j<n&&cc[ord[j]]==cc[ord[i]])j++;
      int L=j-i;bool tw=true;for(int k=i+1;k<j;k++)if(colrows[ord[k]]!=colrows[ord[i]])tw=false;
      if(!tw&&L<bl){bl=L;bs=i;}i=j;}
    if(bl==99){
      int pos[10];for(int k=0;k<n;k++)pos[ord[k]]=k;
      unsigned short R[10];for(int i=0;i<r;i++){unsigned x=0;for(unsigned m=a[i];m;m&=m-1)x|=1u<<pos[__builtin_ctz(m)];R[i]=x;}
      sort(R,R+r);u128 k=0;for(int i=0;i<r;i++)k=k<<10|R[i];
      if(!has||k<best){best=k;has=true;}return;
    }
    vector<unsigned short> seen;
    for(int k=bs;k<bs+bl;k++){int v=ord[k];if(find(seen.begin(),seen.end(),colrows[v])!=seen.end())continue;seen.push_back(colrows[v]);
      u64 c2[10],r2[10];memcpy(c2,cc,sizeof c2);memcpy(r2,rc,sizeof r2);c2[v]=mix(c2[v]+0xabcdef);refine(c2,r2);rec(c2,r2);}
  }
  u128 operator()(const Mat&M){
    r=M.r;a=M.a;has=false;for(int j=0;j<n;j++){colrows[j]=0;for(int i=0;i<r;i++)if(a[i]>>j&1)colrows[j]|=1<<i;}
    u64 cc[10],rc[10];for(int j=0;j<n;j++)cc[j]=mix(__builtin_popcount(colrows[j])+99);for(int i=0;i<10;i++)rc[i]=5;
    refine(cc,rc);rec(cc,rc);return best;
  }
};
struct H{size_t operator()(const u128&x)const{return mix((u64)x)^mix((u64)(x>>64)+7);}};
int main(int argc,char**argv){
  int k=atoi(argv[1]);getenv_tw=getenv("TWINS")!=nullptr;int maxD=argc>2?atoi(argv[2]):1000;const char*out=argc>3?argv[3]:"out.txt";
  vector<unsigned short> rows;for(int m=0;m<1<<n;m++)if(__builtin_popcount(m)==k)rows.push_back(m);
  vector<Mat> cur;{Mat M;M.r=1;M.a[0]=(1<<k)-1;cur.push_back(M);}
  Canon C;
  for(int r=1;r<n;r++){
    unordered_set<u128,H> seen;vector<Mat> nxt;
    int left=n-r-1;
    for(auto&M:cur){
      int def[10];for(int j=0;j<n;j++){def[j]=k;for(int i=0;i<r;i++)def[j]-=M.a[i]>>j&1;}
      int D=0;for(int i=0;i<r;i++)for(int l=0;l<i;l++){int h=__builtin_popcount(M.a[i]&M.a[l]);if(h==0||h==3)D++;}
      unsigned must=0,can=0;for(int j=0;j<n;j++){if(def[j]>left+1){must=0;can=0;break;}if(def[j]==left+1)must|=1<<j;if(def[j]>0)can|=1<<j;}
      if(!can)continue;
      // use one representative per type of column twin classes: skip rows that are equivalent under twin columns
      int tw[10];for(int j=0;j<n;j++){tw[j]=-1;for(int l=0;l<j;l++){bool same=true;for(int i=0;i<r;i++)if((M.a[i]>>j&1)!=(M.a[i]>>l&1))same=false;if(same)tw[j]=l;}}
      for(auto m:rows){ 
        if((m&must)!=must||(m&~can))continue;
        bool ok=true;for(int j=0;j<n&&ok;j++)if(tw[j]>=0&&(m>>j&1)&&!(m>>tw[j]&1))ok=false; if(!ok)continue;
        int d=D;for(int i=0;i<r&&ok;i++){int h=__builtin_popcount(M.a[i]&m);if(h==k&&!getenv_tw)ok=false;if(k==4&&(h==0||h==3))d++;}
        if(!ok||d>maxD)continue;
        Mat Z=M;Z.a[r]=m;Z.r=r+1;
        if(r+1==n){bool t=false;unsigned short c[10];for(int j=0;j<n;j++){c[j]=0;for(int i=0;i<n;i++)if(Z.a[i]>>j&1)c[j]|=1<<i;for(int l=0;l<j;l++)if(c[l]==c[j])t=true;}if(t&&!getenv_tw)continue;}
        u128 key=C(Z);
        if(seen.insert(key).second){Mat Y;Y.r=r+1;u128 x=key;for(int i=r;i>=0;i--){Y.a[i]=x&1023;x>>=10;}nxt.push_back(Y);}
      }
    }
    cur.swap(nxt);fprintf(stderr,"rows %d classes %zu\n",r+1,cur.size());
  }
  FILE*f=fopen(out,"w");for(auto&M:cur){for(int i=0;i<n;i++)fprintf(f,"%d%c",M.a[i],i+1<n?' ':'\n');}fclose(f);
}
