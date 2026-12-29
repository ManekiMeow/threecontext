// all symmetric integer matrices A = m-2 (m = codegrees of the rows) with the right row sums and V_o <= Vmax_o for some omitted row o;
// for each the exact spectrum; reports the maximum of sum_{i != o} [(sqrt W)_ii - c_i] over A and o.
#include <bits/stdc++.h>
using namespace std; const int n=10;
int d[n],a[n],sg[n];double c[n],Wd[n],vm[n],off[n][n];int A[n][n];long long leaves,nodes;double best;int bA[n][n];int bo;
static void eig(double M[n][n],double V[n][n]){for(int i=0;i<n;i++)for(int j=0;j<n;j++)V[i][j]=i==j;
  for(int sw=0;sw<40;sw++){double o=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)o+=M[i][j]*M[i][j];if(o<1e-24)break;
    for(int p=0;p<n;p++)for(int q=p+1;q<n;q++){double x=M[p][q];if(fabs(x)<1e-16)continue;double th=(M[q][q]-M[p][p])/(2*x),t=(th>=0?1:-1)/(fabs(th)+sqrt(th*th+1)),cc=1/sqrt(t*t+1),s=t*cc;
      for(int k=0;k<n;k++){double u=M[k][p],v=M[k][q];M[k][p]=cc*u-s*v;M[k][q]=s*u+cc*v;}
      for(int k=0;k<n;k++){double u=M[p][k],v=M[q][k];M[p][k]=cc*u-s*v;M[q][k]=s*u+cc*v;}
      for(int k=0;k<n;k++){double u=V[k][p],v=V[k][q];V[k][p]=cc*u-s*v;V[k][q]=s*u+cc*v;}}}}
int hi(int i,int k){return d[i]==d[k]?d[i]-3:min(d[i],d[k])-2;}     // distinct lists
long long psd;
void leaf(){leaves++;double M[n][n],V[n][n];for(int i=0;i<n;i++)for(int k=0;k<n;k++)M[i][k]=i==k?Wd[i]:A[i][k]+off[i][k];eig(M,V);
  double w[n];bool neg=false;for(int i=0;i<n;i++){w[i]=M[i][i];if(w[i]<-1e-7)neg=true;}if(neg){return;}psd++;
  double r[n],s=0;for(int i=0;i<n;i++){r[i]=-c[i];for(int k=0;k<n;k++)r[i]+=sqrt(max(w[k],0.))*V[i][k]*V[i][k];s+=r[i];}
  for(int o=0;o<n;o++)if(s-r[o]>best){best=s-r[o];bo=o;memcpy(bA,A,sizeof A);}}
// lower bound of 2*sum over remaining pairs restricted to rows >= r with residual sums: sum over rows of the best integer completion
double rowmin(int i,int r,int res,int o){ // entries k>=r, k!=i ; weight 1 each (pair counted from both ends), for o: weight of pairs with o is 1 in total -> 1/2 from each end
  int m[n];int cnt=0;int idx[n];double v=0;for(int k=r;k<n;k++)if(k!=i){idx[cnt++]=k;}
  if(!cnt)return res==0?0:1e9;int s=0;double wt[n],of[n];for(int q=0;q<cnt;q++){m[q]=-2;s-=2;of[q]=off[i][idx[q]];wt[q]=(i==o||idx[q]==o)?.5:1;}
  if(s>res)return 1e9;while(s<res){int b=-1;double g=1e18;for(int q=0;q<cnt;q++)if(m[q]<hi(i,idx[q])){double z=wt[q]*(2*(m[q]+of[q])+1);if(z<g){g=z;b=q;}}if(b<0)return 1e9;m[b]++;s++;}
  for(int q=0;q<cnt;q++)v+=wt[q]*(m[q]+of[q])*(m[q]+of[q]);return v;}
void rowrec(int r,int k,int res[n],double part[n],int grp[n]);
void next(int r,int res[n],double part[n],int grp[n]){ // rows < r complete
  nodes++;if(r==n){for(int o=0;o<n;o++)if(part[o]<=vm[o]){leaf();return;}return;}
  bool ok=false;for(int o=0;o<n&&!ok;o++){double v=part[o];for(int i=r;i<n&&v<=vm[o];i++)v+=rowmin(i,r,res[i],o);if(v<=vm[o]+1e-9)ok=true;}
  if(!ok)return;rowrec(r,r+1,res,part,grp);}
void rowrec(int r,int k,int res[n],double part[n],int grp[n]){
  if(k==n){if(res[r])return;int g2[n];map<pair<int,int>,int> id;for(int i=r+1;i<n;i++){auto p=make_pair(grp[i],A[r][i]);if(!id.count(p))id[p]=id.size();g2[i]=id[p];}
    int r2[n];memcpy(r2,res,sizeof r2);double p2[n];memcpy(p2,part,sizeof p2);next(r+1,r2,p2,g2);return;}
  int top=hi(r,k);if(k>r+1&&grp[k]==grp[k-1])top=min(top,A[r][k-1]);   // interchangeable: nonincreasing (members of a group must be adjacent, see main)
  // a group may not be contiguous: look back for the last member
  for(int q=k-1;q>r;q--)if(grp[q]==grp[k]){top=min(top,A[r][q]);break;}
  for(int x=top;x>=-2;x--){int left=n-1-k;int rr=res[r]-x;if(rr>2*left||rr<-2*left)continue;
    double q=(x+off[r][k])*(x+off[r][k]);bool ok=false;double p2[n];for(int o=0;o<n;o++){p2[o]=part[o]+((o==r||o==k)?1:2)*q;if(p2[o]<=vm[o])ok=true;}if(!ok)continue;
    A[r][k]=A[k][r]=x;int r2[n];memcpy(r2,res,sizeof r2);r2[r]-=x;r2[k]-=x;rowrec(r,k+1,r2,p2,grp);A[r][k]=A[k][r]=0;}}
int main(){ifstream f("t3_dfs_in.txt");string nm;map<string,double> top;long long tot=0;clock_t t0=clock();
  while(f>>nm){for(int i=0;i<n;i++)f>>d[i];for(int i=0;i<n;i++)f>>a[i];for(int i=0;i<n;i++)f>>c[i];for(int i=0;i<n;i++)f>>Wd[i];for(int i=0;i<n;i++)f>>vm[i];for(int i=0;i<n;i++)for(int k=0;k<n;k++)f>>off[i][k];
    int res[n],grp[n];double part[n];map<pair<int,int>,int> id;for(int i=0;i<n;i++){sg[i]=4*d[i]-a[i]-18;res[i]=sg[i];part[i]=0;auto p=make_pair(d[i],a[i]);if(!id.count(p))id[p]=id.size();grp[i]=id[p];}
    memset(A,0,sizeof A);leaves=nodes=psd=0;best=-1e9;next(0,res,part,grp);tot+=leaves;
    printf("%s rows",nm.c_str());for(int i=0;i<n;i++)printf(" %d%d",d[i],a[i]);printf(" : matrices %lld (semidefinite %lld) nodes %lld max sum of nine %.5f time %.1f\n",leaves,psd,nodes,best,(clock()-t0)/1e6);fflush(stdout);
    if(!top.count(nm))top[nm]=-1e9;top[nm]=max(top[nm],best);}
  for(auto&p:top)printf("%s overall maximum %.5f\n",p.first.c_str(),p.second);printf("total %lld\n",tot);}
