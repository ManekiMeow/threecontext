/* own check of completeness of the lists of k-regular 10x10 bipartite graphs (rows and columns not exchanged):
   automorphism orders by backtracking over row permutations (multiset of partial columns must agree), and pairwise non-isomorphism (hash of a weighted colour refinement, then backtracking on equal hashes) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u; typedef struct {int r[10]; u h;} G;
static int ca[11][10],cb[11][10],used,first; static int *RA,*RB; static u cnt;
static void rec(int t){
  if(first&&cnt) return;
  if(t==10){ int c[1024]={0}; u m=1; for(int j=0;j<10;j++) m*=++c[ca[10][j]]; cnt+=m; return; }
  for(int j=0;j<10;j++) ca[t+1][j]=ca[t][j]|((RA[t]>>j&1)<<t);
  for(int s=0;s<10;s++) if(!(used>>s&1)){
    static int c[1024]; int ok=1;
    for(int j=0;j<10;j++){ cb[t+1][j]=cb[t][j]|((RB[s]>>j&1)<<t); c[ca[t+1][j]]++; c[cb[t+1][j]]--; }
    for(int j=0;j<10;j++){ if(c[ca[t+1][j]]||c[cb[t+1][j]]) ok=0; }
    for(int j=0;j<10;j++) c[ca[t+1][j]]=c[cb[t+1][j]]=0;
    if(ok){ used|=1<<s; int sv[10]; memcpy(sv,cb[t+1],sizeof sv); rec(t+1); memcpy(cb[t+1],sv,sizeof sv); used&=~(1<<s); }
  }
}
static u iso(int*a,int*b,int f){ RA=a;RB=b;first=f;cnt=0;used=0; memset(ca[0],0,sizeof ca[0]); memset(cb[0],0,sizeof cb[0]); rec(0); return cnt; }
static u mix(u x){ x^=x>>30; x*=0xbf58476d1ce4e5b9ULL; x^=x>>27; x*=0x94d049bb133111ebULL; return x^(x>>31); }
static u hash(int*r){ int c[10]={0}; for(int i=0;i<10;i++)for(int j=0;j<10;j++) if(r[i]>>j&1) c[j]|=1<<i;
  u x[10],y[10]; for(int i=0;i<10;i++) x[i]=y[i]=1;
  for(int k=0;k<4;k++){ u X[10],Y[10];
    for(int i=0;i<10;i++){ u s=0,t=0,e=0,f=0; for(int j=0;j<10;j++){ s+=mix(x[j]*37+__builtin_popcount(r[i]&r[j])+(i==j)*99); t+=mix(y[j]*41+__builtin_popcount(c[i]&c[j])+(i==j)*99);
        if(r[i]>>j&1) e+=mix(y[j]*53+7); if(c[i]>>j&1) f+=mix(x[j]*59+11); } X[i]=mix(s*3+mix(e)*5+x[i]); Y[i]=mix(t*3+mix(f)*5+y[i]); }
    memcpy(x,X,sizeof x); memcpy(y,Y,sizeof y); }
  u a=0,b=0; for(int i=0;i<10;i++){a+=mix(x[i]);b+=mix(y[i]);} return mix(a*3+b*7); }
static int cmp(const void*a,const void*b){ u x=((G*)a)->h,y=((G*)b)->h; return x<y?-1:x>y; }
int main(int n,char**v){ FILE*f=fopen(v[1],"r"); char l[4096]; G*g=malloc(sizeof(G)*200000); int m=0,k=atoi(v[2]);
  while(fgets(l,sizeof l,f)){ int q=0; for(char*p=l;*p&&q<10;){ if(*p>='0'&&*p<='9'){ g[m].r[q++]=strtol(p,&p,10);} else p++; } if(q==10){ int c[10]={0}; for(int i=0;i<10;i++){ if(__builtin_popcount(g[m].r[i])!=k||g[m].r[i]>1023) {puts("BAD");return 1;} for(int j=0;j<10;j++) c[j]+=g[m].r[i]>>j&1; } for(int j=0;j<10;j++) if(c[j]!=k){puts("BAD");return 1;} g[m].h=hash(g[m].r); m++; } }
  static u hist[400000]; u big=0; for(int i=0;i<m;i++){ u a=iso(g[i].r,g[i].r,0); printf("a %llu\n",a); (void)hist; if(a>big) big=a; }
  qsort(g,m,sizeof(G),cmp); int col=0,dup=0; for(int i=0;i<m;i++) for(int j=i+1;j<m&&g[j].h==g[i].h;j++){ col++; if(iso(g[i].r,g[j].r,1)) dup++; }
  printf("graphs %d largest group %llu equal hashes %d isomorphic pairs %d\n",m,big,col,dup); return 0; }
