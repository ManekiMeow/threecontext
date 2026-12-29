// Build and use:  g++ -O3 -march=native -o full full.cpp;  ./full 10 10 10 0 0 escapes.txt - eval   (values t; floating point, guidance only)
// Adversary for the UNRESTRICTED ten-row test: maximise t(H) over maximal triangle-free tripartite supports H with every side degree >= 1, where
// t(H) = max t :  Gram[context(j) u N(j)] - t I >= 0 for all j,  sum_i X_iv = p_v per context,  sum p = 1 per context,  p <= 1/9.   t(H) < 0  <=>  H is excluded.
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; const int NV=34, ME=260, QM=34;
int sz[3],n,ctx[40],ps[40]; u64 cm[3]; mt19937_64 rng; struct G{u64 a[40];};
inline int pc(u64 x){return __builtin_popcountll(x);} inline double U(){return uniform_real_distribution<double>(0,1)(rng);} inline int R(int k){return rng()%k;}
void add(G&g,int u,int w){g.a[u]|=1ull<<w;g.a[w]|=1ull<<u;} void del(G&g,int u,int w){g.a[u]&=~(1ull<<w);g.a[w]&=~(1ull<<u);}
void grow(G&g){ static vector<pair<int,int>> P; P.clear(); for(int u=0;u<n;u++)for(int w=u+1;w<n;w++) if(ctx[u]!=ctx[w]&&!(g.a[u]>>w&1)&&!(g.a[u]&g.a[w])) P.push_back({u,w}); shuffle(P.begin(),P.end(),rng); for(auto&e:P) if(!(g.a[e.first]&g.a[e.second])) add(g,e.first,e.second);}
bool ok(const G&g){for(int v=0;v<n;v++)for(int c=0;c<3;c++) if(c!=ctx[v]&&!(g.a[v]&cm[c])) return false; return true;}
long nbad=0; struct Q{double q[NV][12][12];}; // context block of the dual matrix of each event
bool chol(vector<double>&A,int k){ for(int j=0;j<k;j++){ double d=A[j*k+j]; for(int s=0;s<j;s++) d-=A[j*k+s]*A[j*k+s]; if(!(d>0)) return false; d=sqrt(d); A[j*k+j]=d; for(int i=j+1;i<k;i++){ double x=A[i*k+j]; for(int s=0;s<j;s++) x-=A[i*k+s]*A[j*k+s]; A[i*k+j]=x/d; } } return true; }
double tval(const G&g,Q*out,double reject,double gap){ // returns t (lower value), or -9 if certainly below reject
  static int eid[NV][NV]; vector<pair<int,int>> E; for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) if(g.a[a]>>b&1){eid[a][b]=eid[b][a]=n+E.size(); E.push_back({a,b});}
  int m=E.size(),N=n+m,K=3+2*n; vector<vector<double>> A(K,vector<double>(N+1,0)); for(int v=0;v<n;v++)A[ctx[v]][v]=1; for(int c=0;c<3;c++)A[c][N]=1;
  {int r=3; for(int v=0;v<n;v++)for(int c=0;c<3;c++) if(c!=ctx[v]){A[r][v]=-1; for(u64 p=g.a[v]&cm[c];p;p&=p-1)A[r][eid[v][__builtin_ctzll(p)]]=1; r++;}}
  vector<int> piv; vector<char> isp(N,0); int r=0; for(int j=N-1;j>=0&&r<K;j--){int b=r; for(int i=r;i<K;i++) if(fabs(A[i][j])>fabs(A[b][j]))b=i; if(fabs(A[b][j])<1e-9)continue; swap(A[b],A[r]); double d=A[r][j]; for(auto&x:A[r])x/=d; for(int i=0;i<K;i++) if(i!=r&&A[i][j]!=0){double f=A[i][j]; for(int k=0;k<=N;k++)A[i][k]-=f*A[r][k];} piv.push_back(j);isp[j]=1;r++;}
  for(int i=r;i<K;i++) if(fabs(A[i][N])>1e-7) return -9; // inconsistent
  vector<int> fr; for(int j=0;j<N;j++) if(!isp[j]) fr.push_back(j); int f=fr.size(),M=f+1;
  vector<vector<pair<int,double>>> B(N); vector<double> x(N,0); for(int k=0;k<f;k++)B[fr[k]].push_back({k,1.0}); for(int i=0;i<r;i++){x[piv[i]]=A[i][N]; for(int k=0;k<f;k++) if(fabs(A[i][fr[k]])>1e-12)B[piv[i]].push_back({k,-A[i][fr[k]]});}
  { // least-squares start near p uniform, X proportional
    vector<double> x1(N); for(int v=0;v<n;v++)x1[v]=1.0/sz[ctx[v]]; for(int e=0;e<m;e++){int a=E[e].first,b=E[e].second; x1[n+e]=.5*(x1[a]/pc(g.a[a]&cm[ctx[b]])+x1[b]/pc(g.a[b]&cm[ctx[a]]));}
    vector<double> H(f*f,0),q(f,0); for(int i=0;i<N;i++){double d=x1[i]-x[i],w=i<n?20:1; for(auto&u:B[i]){q[u.first]+=w*u.second*d; for(auto&v:B[i])H[u.first*f+v.first]+=w*u.second*v.second;}} for(int k=0;k<f;k++)H[k*f+k]+=1e-9;
    if(!chol(H,f))return -9; for(int i=0;i<f;i++){for(int s=0;s<i;s++)q[i]-=H[i*f+s]*q[s]; q[i]/=H[i*f+i];} for(int i=f-1;i>=0;i--){for(int s=i+1;s<f;s++)q[i]-=H[s*f+i]*q[s]; q[i]/=H[i*f+i];} for(int i=0;i<N;i++)for(auto&u:B[i])x[i]+=u.second*q[u.first]; }
  const double cap=1.0/9; double mx=0; for(int v=0;v<n;v++)mx=max(mx,x[v]); if(mx>cap-1e-6) return -9; // cannot start (should not happen for sizes >= 10)
  static int V[NV][QM],qn[NV]; double nu=n; for(int j=0;j<n;j++){int q=0; for(int i=0;i<n;i++) if(ctx[i]==ctx[j])V[j][q++]=i; for(u64 p=g.a[j];p;p&=p-1)V[j][q++]=__builtin_ctzll(p); qn[j]=q; nu+=q;}
  double t=-1; static double L[NV][QM][QM],W[NV][QM][QM];
  auto fact=[&](const vector<double>&y,double tt,bool inv,double&ld)->bool{ ld=0; for(int v=0;v<n;v++){if(y[v]>=cap)return false; ld+=log(cap-y[v]);}
    for(int j=0;j<n;j++){int q=qn[j],c0=sz[ctx[j]]; auto&l=L[j]; for(int a=0;a<q;a++){for(int b=0;b<a;b++)l[a][b]=(a>=c0&&b<c0&&(g.a[V[j][a]]>>V[j][b]&1))?y[eid[V[j][a]][V[j][b]]]:0; l[a][a]=y[V[j][a]]-tt;}
      for(int a=0;a<q;a++){for(int b=0;b<=a;b++){double s=l[a][b]; for(int k=0;k<b;k++)s-=l[a][k]*l[b][k]; if(a==b){if(!(s>1e-15))return false; l[a][a]=sqrt(s); ld+=log(s);} else l[a][b]=s/l[b][b];}}
      if(inv){ static double I[QM][QM]; for(int a=0;a<q;a++){for(int b=0;b<a;b++){double s=0; for(int k=b;k<a;k++)s-=l[a][k]*I[k][b]; I[a][b]=s/l[a][a];} I[a][a]=1/l[a][a];} for(int a=0;a<q;a++)for(int b=0;b<=a;b++){double s=0; for(int k=a;k<q;k++)s+=I[k][a]*I[k][b]; W[j][a][b]=W[j][b][a]=s;}} } return true;};
  double ld; while(!fact(x,t,false,ld)){t*=1.6; if(t<-1e4)return -9;}
  vector<double> H((N+1)*(N+1)),gr(N+1),HB((N+1)*M),S(M*M),q(M); double mu=0.02;
  double conv=0; for(int outer=0;outer<40;outer++){ for(int it=0;it<60;it++){
      if(!fact(x,t,true,ld)) return -9; double F0=-t/mu-ld; fill(H.begin(),H.end(),0); fill(gr.begin(),gr.end(),0); int D=N+1; gr[N]=-1/mu; for(int v=0;v<n;v++){double d=1/(cap-x[v]);gr[v]+=d;H[v*D+v]+=d*d;}
      for(int j=0;j<n;j++){int qk=qn[j],c0=sz[ctx[j]]; auto&w=W[j]; static double W2[QM][QM]; for(int a=0;a<qk;a++)for(int b=a;b<qk;b++){double s=0; for(int k=0;k<qk;k++)s+=w[a][k]*w[b][k]; W2[a][b]=W2[b][a]=s;}
        static int va[QM*10],aa[QM*10],bb[QM*10]; int c=0; for(int a=c0;a<qk;a++)for(int b=0;b<c0;b++) if(g.a[V[j][a]]>>V[j][b]&1){va[c]=eid[V[j][a]][V[j][b]];aa[c]=a;bb[c]=b;c++;}
        for(int a=0;a<qk;a++){int i=V[j][a]; gr[i]-=w[a][a]; gr[N]+=w[a][a]; H[N*D+N]+=W2[a][a]; H[i*D+N]-=W2[a][a]; for(int b=0;b<qk;b++)H[i*D+V[j][b]]+=w[a][b]*w[a][b]; for(int e=0;e<c;e++)H[i*D+va[e]]+=2*w[a][aa[e]]*w[a][bb[e]];}
        for(int e=0;e<c;e++){gr[va[e]]-=2*w[aa[e]][bb[e]]; H[va[e]*D+N]-=2*W2[aa[e]][bb[e]]; for(int h=0;h<c;h++)H[va[e]*D+va[h]]+=2*(w[aa[e]][aa[h]]*w[bb[e]][bb[h]]+w[aa[e]][bb[h]]*w[bb[e]][aa[h]]);} }
      for(int i=0;i<n;i++)for(int e=n;e<N;e++)H[e*D+i]=H[i*D+e]; for(int i=0;i<N;i++)H[N*D+i]=H[i*D+N];
      fill(HB.begin(),HB.end(),0); fill(S.begin(),S.end(),0); fill(q.begin(),q.end(),0);
      for(int i=0;i<=N;i++){double*o=&HB[i*M]; const double*h=&H[i*D]; for(int k=0;k<N;k++) if(h[k]!=0) for(auto&u:B[k])o[u.first]+=h[k]*u.second; o[f]=h[N];}
      for(int i=0;i<N;i++)for(auto&u:B[i]){q[u.first]+=u.second*gr[i]; for(int k=0;k<M;k++)S[u.first*M+k]+=u.second*HB[i*M+k];} q[f]=gr[N]; for(int k=0;k<M;k++)S[f*M+k]=HB[N*M+k];
      vector<double> C=S,d(M); for(int k=0;k<M;k++)C[k*M+k]*=1+1e-11; if(!chol(C,M))return -9; for(int i=0;i<M;i++){d[i]=-q[i]; for(int s=0;s<i;s++)d[i]-=C[i*M+s]*d[s]; d[i]/=C[i*M+i];} for(int i=M-1;i>=0;i--){for(int s=i+1;s<M;s++)d[i]-=C[s*M+i]*d[s]; d[i]/=C[i*M+i];}
      double dec=0; for(int i=0;i<M;i++)dec-=q[i]*d[i]; if(dec<0.02){conv=0;break;} vector<double> dx(N,0); for(int i=0;i<N;i++)for(auto&u:B[i])dx[i]+=u.second*d[u.first];
      double al=1,ba=0,bF=F0; vector<double> y(N); for(int k=0;k<40;k++,al*=.65){for(int i=0;i<N;i++)y[i]=x[i]+al*dx[i]; double l2; if(!fact(y,t+al*d[f],false,l2))continue; double F=-(t+al*d[f])/mu-l2; if(F<bF){bF=F;ba=al;} else if(ba>0)break;} if(ba==0)break; for(int i=0;i<N;i++)x[i]+=ba*dx[i]; t+=ba*d[f]; conv=dec; }
    if(t+1.3*nu*mu<reject) return -9; if(nu*mu<gap)break; mu/=7; } if(conv>1) nbad++;
  if(out){double l2; if(!fact(x,t,true,l2))return t; for(int j=0;j<n;j++){int c0=sz[ctx[j]]; for(int a=0;a<c0;a++)for(int b=0;b<c0;b++)out->q[j][a][b]=mu*W[j][a][b];}}
  return t+nu*mu*0.5; }
double proxy(const G&g,const Q&Z){ double z[40]={0}; for(int j=0;j<n;j++)for(int i=0;i<n;i++) if(ctx[i]==ctx[j]) z[i]+=Z.q[j][ps[i]][ps[i]];
  for(int v=0;v<n;v++)for(int c=0;c<3;c++) if(c!=ctx[v]){int S[14],k=0; for(u64 p=g.a[v]&cm[c];p;p&=p-1)S[k++]=__builtin_ctzll(p); double A[13][14]; for(int a=0;a<k;a++){for(int b=0;b<k;b++){double s=0; for(int h=0;h<k;h++)s+=Z.q[S[h]][ps[S[a]]][ps[S[b]]]; A[a][b]=s;} A[a][a]+=1e-13; A[a][k]=1;}
      for(int i=0;i<k;i++)for(int r=i+1;r<k;r++){double t=A[r][i]/A[i][i]; for(int j=i;j<=k;j++)A[r][j]-=t*A[i][j];} double b[13],s1=0; for(int i=k-1;i>=0;i--){double t=A[i][k]; for(int j=i+1;j<k;j++)t-=A[i][j]*b[j]; b[i]=t/A[i][i]; s1+=b[i];} if(s1>0)z[v]-=1/s1;}
  double tot=0; for(int c=0;c<3;c++){vector<double> y; for(int v=0;v<n;v++) if(ctx[v]==c)y.push_back(z[v]); sort(y.rbegin(),y.rend()); for(int i=0;i<9;i++)tot+=y[i];} return tot/9; }
int main(int c,char**v){ // full nA nB nC seed seconds startfile outfile [eval]
  for(int i=0;i<3;i++){sz[i]=atoi(v[1+i]);cm[i]=0;for(int k=0;k<sz[i];k++){ctx[n]=i;ps[n]=k;cm[i]|=1ull<<n;n++;}} int seed=atoi(v[4]); double lim=atof(v[5]); rng.seed(seed);
  vector<G> st; {ifstream f(v[6]); string l; while(getline(f,l)){istringstream s(l); G g; memset(&g,0,sizeof g); int a,b; while(s>>a>>b)add(g,a,b); st.push_back(g);}}
  if(c>8){ for(size_t i=0;i<st.size();i++){auto t0=chrono::steady_clock::now(); double t=tval(st[i],nullptr,-8,1e-6); printf("%zu t %.6f  %.0f ms\n",i,t,1e3*chrono::duration<double>(chrono::steady_clock::now()-t0).count());} return 0; }
  auto T0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-T0).count();}; long sdp=0,px=0; double best=-9; G B; vector<double> rb; static Q Z,Y; int rounds=max(1,(int)(lim/45)); 
  for(int r=0;r<rounds;r++){ G g=st[(seed+r)%st.size()]; grow(g); int tr=0; while(!ok(g)&&tr++<2000){for(int k=0;k<4;k++){int u=R(n),w=R(n); if(ctx[u]==ctx[w])continue; for(u64 p=g.a[u]&g.a[w];p;p&=p-1)del(g,__builtin_ctzll(p),R(2)?u:w); add(g,u,w);} grow(g);} double cur=tval(g,&Z,-8,3e-5); double t1=el(),end=lim*(r+1)/rounds,rbest=cur;
    while(el()<end){ double f=(el()-t1)/(end-t1),T=6e-4*pow(0.03,f); G bh; double bp=-9; for(int k=0;k<60;k++){ G h=g; int mv=1+(U()<.4)+(U()<.2); for(int q=0;q<mv;q++){int u=R(n),w=R(n); if(ctx[u]==ctx[w])continue; if(h.a[u]>>w&1){del(h,u,w);continue;} for(u64 p=h.a[u]&h.a[w];p;p&=p-1)del(h,__builtin_ctzll(p),R(2)?u:w); add(h,u,w);} grow(h); if(!ok(h)||!memcmp(&h,&g,sizeof(u64)*n))continue; px++; double x=proxy(h,Z)-T*log(-log(U()+1e-300)+1e-300); if(x>bp){bp=x;bh=h;} }
      if(bp<-8)continue; double thr=cur+T*log(U()+1e-300),t=tval(bh,&Y,thr,3e-5); sdp++; if(t>=thr){g=bh;cur=t;Z=Y; if(t>rbest)rbest=t; if(t>best){best=t;B=g;}} }
    rb.push_back(rbest); }
  printf("(uncentred %ld) sizes %d %d %d seed %d SDPs %ld proxies %ld best per round:",nbad,sz[0],sz[1],sz[2],seed,sdp,px); for(double x:rb)printf(" %.5f",x); if(best>-8){double t=tval(B,nullptr,-8,1e-7); printf(" | best refined %.6f",t); ofstream o(v[7],ios::app); for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) if(B.a[a]>>b&1)o<<a<<" "<<b<<" "; o<<"\n";} puts(""); }
