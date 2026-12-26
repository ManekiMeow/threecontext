// r2close: RIGOROUS interval branch and bound for the rank-two window with m = 1 (n_t = 6).  Derived from round-6 ref_bb_iv.cpp
// (same interval arithmetic, same frame, same interval LDL* test).  Box parameters (round-6 parametrisation):
//   b8,b9 in [0,pi/4] (k_j = cos 2b_j = cosines of the principal angles of (L,B1)), t,phi in [0,pi] (eigenvector e of W_LL for its
//   pinned eigenvalue s), t' in [0,pi] (reflection W_B; absent when W_B = P_B, then phi = 0).
// For a box the code proves, for one (lam >= 0, mu > 0) chosen in floating point:
//   for w = 1,0,-1:  F_0(s E + w (P_L - E), W_B, mu) <= Fbar(w)   (Z >= 0, Z >= M_centre by interval LDL*, + perturbation bound err(w))
//   for all eps in [0, emax]:  lam*PHI1(h1,h2,eps) + Fbar(0) + sqrt(delta^2 + 3eps/4) - (3/4) mu eps <= (7/12)(2+lam),
//   delta = max(Fbar(1)-Fbar(0), Fbar(-1)-Fbar(0), 0), emax = min(0.1479, (4/3)(qmax8+qmax9-1/4)).
// Boxes are dropped only if: qmax8+qmax9 < 1/4 (no admissible eps), k8 > k9 on the whole box (symmetry), or max_eps PHI1 <= 7/12.
// Library assumption (as in ref_bb_iv): |cos|,|sin| of glibc have error < 4e-16 (we add 4.5e-16), sqrt correctly rounded.
// compile: g++ -O2 -ffp-contract=off ; usage: r2_bb s(+1|-1) tyB(p|r) seconds [sampletest]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <complex>
#include <algorithm>
#include <ctime>
#include <random>
typedef std::complex<double> C; static const double PI=3.14159265358979323846,EPS=2.220446049250313e-16;
static inline double dn(double x){return x-(std::fabs(x)*EPS+1e-300);} static inline double up(double x){return x+(std::fabs(x)*EPS+1e-300);}
struct I{double lo,hi;I(double a=0):lo(a),hi(a){}I(double a,double b):lo(a),hi(b){}};
static inline I operator+(I a,I b){return I(dn(a.lo+b.lo),up(a.hi+b.hi));} static inline I operator-(I a,I b){return I(dn(a.lo-b.hi),up(a.hi-b.lo));}
static inline I operator-(I a){return I(-a.hi,-a.lo);}
static inline I operator*(I a,I b){double p=a.lo*b.lo,q=a.lo*b.hi,r=a.hi*b.lo,s=a.hi*b.hi;return I(dn(std::min(std::min(p,q),std::min(r,s))),up(std::max(std::max(p,q),std::max(r,s))));}
static inline I inv(I d){return I(dn(1/d.hi),up(1/d.lo));}
static inline I sqr(I a){double m=(a.lo<=0&&a.hi>=0)?0:std::min(a.lo*a.lo,a.hi*a.hi);return I(std::max(0.,dn(m)),up(std::max(a.lo*a.lo,a.hi*a.hi)));}
static inline I Isqrt(I a){return I(std::max(0.,dn(std::sqrt(std::max(0.,a.lo)))-4e-16),up(std::sqrt(a.hi))+4e-16);}
static inline I Icos(double x){double c=std::cos(x);return I(c-4.5e-16,c+4.5e-16);} static inline I Isin(double x){double s=std::sin(x);return I(s-4.5e-16,s+4.5e-16);}
static inline I Imax(I a,I b){return I(std::max(a.lo,b.lo),std::max(a.hi,b.hi));} static inline I Imin(I a,I b){return I(std::min(a.lo,b.lo),std::min(a.hi,b.hi));}
struct CI{I re,im;}; static inline CI operator+(CI a,CI b){return {a.re+b.re,a.im+b.im};} static inline CI operator-(CI a,CI b){return {a.re-b.re,a.im-b.im};}
static inline CI operator*(CI a,CI b){return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re};} static inline CI conj(CI a){return {a.re,-a.im};}
static inline CI sc(I s,CI a){return {s*a.re,s*a.im};}
static bool posdef(CI M[4][4]){
  for(int k=0;k<4;k++){I d=M[k][k].re;if(!(d.lo>0))return false;I di=inv(d);
    for(int r=k+1;r<4;r++)for(int c=k+1;c<=r;c++){CI t=sc(di,M[r][k]*conj(M[c][k]));M[r][c]=M[r][c]-t;}}
  return true;}
static void eig4(C M[4][4],C V[4][4],double*D){C A[4][4];double nrm=0;
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){A[i][j]=M[i][j];V[i][j]=(i==j);nrm+=std::norm(M[i][j]);}
  for(int sw=0;sw<30;sw++){double off=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)off+=std::norm(A[i][j]);if(off<1e-28*nrm+1e-300)break;
    for(int p=0;p<4;p++)for(int q=p+1;q<4;q++){double g=std::abs(A[p][q]);if(g<1e-300)continue;C e=A[p][q]/g;double th=(A[q][q].real()-A[p][p].real())/(2*g);
      double t=(th>=0?1.:-1.)/(std::fabs(th)+std::sqrt(th*th+1)),c=1/std::sqrt(t*t+1),s=t*c;
      for(int k=0;k<4;k++){C x=A[k][p],y=A[k][q];A[k][p]=c*x-s*std::conj(e)*y;A[k][q]=s*e*x+c*y;x=V[k][p];y=V[k][q];V[k][p]=c*x-s*std::conj(e)*y;V[k][q]=s*e*x+c*y;}
      for(int k=0;k<4;k++){C x=A[p][k],y=A[q][k];A[p][k]=c*x-s*e*y;A[q][k]=s*std::conj(e)*x+c*y;}}}
  for(int i=0;i<4;i++)D[i]=A[i][i].real();}
static inline I qf(I k){return k*(I(1)-k);}
struct Box{double lo[5],hi[5],mu;};
static int S;static char tyB;static const double EMAXG=0.1479;static const int NEPSC=600;
struct Pre{CI W[3][4][4];double lamlo[4],lc[4],err[3],off[3],emax,e[5];I h1,h2;};
static const double WV[3]={1,0,-1};
static void outer(CI W[4][4],I coef,CI*a){for(int i=0;i<4;i++)for(int j=0;j<4;j++)W[i][j]=W[i][j]+sc(coef,a[i]*conj(a[j]));}
// PHI1 upper bound on one eps piece [ea,eb] (all arguments exact doubles) -- monotone in |A|,|B|,c2
static I phiPiece(const Pre&P,double ea,double eb){I Alo=I(P.h1.lo)+I(.75)*I(ea),Ahi=I(P.h1.hi)+I(.75)*I(eb);
  double Am=std::max(std::max(std::fabs(Alo.lo),std::fabs(Alo.hi)),std::max(std::fabs(Ahi.lo),std::fabs(Ahi.hi)));
  I Bm=I(std::max(std::fabs(P.h2.lo),std::fabs(P.h2.hi))),c2=I(.75)*I(eb);
  return Imax(I(Am)+Isqrt(sqr(Bm)+c2),Bm+Isqrt(sqr(I(Am))+c2));}
static int prep(const Box&B,Pre&P){   // 0 ok, 1 infeasible(eps), 2 symmetry, 3 D_AB <= 7/12
  I kl[2],kh[2];double qm[2];
  for(int j=0;j<2;j++){kl[j]=Icos(2*B.hi[j]);kh[j]=Icos(2*B.lo[j]);if(kl[j].lo<0)kl[j].lo=0;if(kl[j].hi<0)kl[j].hi=0;if(kh[j].hi>1)kh[j].hi=1;
    qm[j]=(kl[j].lo<=.5&&kh[j].hi>=.5)?.25:std::max(qf(I(kl[j].lo)).hi,qf(I(kh[j].hi)).hi);}
  if(up(qm[0]+qm[1])<.25)return 1;
  if(kl[0].lo>kh[1].hi)return 2;
  I em=(I(4)*inv(I(3)))*(I(qm[0])+I(qm[1])-I(.25));P.emax=std::min(EMAXG,std::max(0.,em.hi));
  I h8=sqr(I(kl[0].lo,kh[0].hi))-I(.25),h9=sqr(I(kl[1].lo,kh[1].hi))-I(.25);P.h1=Imax(h8,h9);P.h2=Imin(h8,h9);
  {double mx=-1;I sev=I(7)*inv(I(12));const int NP=100;for(int i=0;i<NP;i++){double ea=i?P.emax*i/NP:0,eb=(i==NP-1)?P.emax:P.emax*(i+1)/NP;mx=std::max(mx,phiPiece(P,ea,eb).hi);}
   if(mx<=sev.lo)return 3;}
  double c[5],h[5];for(int j=0;j<5;j++){c[j]=(B.lo[j]+B.hi[j])/2;h[j]=up(std::max(up(B.hi[j]-c[j]),up(c[j]-B.lo[j])));if(h[j]<1e-290)h[j]=0;}
  I c8=Icos(c[0]),s8=Isin(c[0]),c9=Icos(c[1]),s9=Isin(c[1]);CI z={I(0),I(0)};
  CI u8[4]={{c8,I(0)},{s8,I(0)},z,z},u9[4]={z,z,{c9,I(0)},{s9,I(0)}},v8[4]={{c8,I(0)},{-s8,I(0)},z,z},v9[4]={z,z,{c9,I(0)},{-s9,I(0)}};
  I ct=Icos(c[2]/2),st=Isin(c[2]/2);CI f={Icos(c[4]),Isin(c[4])};CI top[4],bot[4];
  for(int i=0;i<4;i++){top[i]=sc(ct,u9[i])+sc(st,f*u8[i]);bot[i]=sc(ct,f*u8[i])-sc(st,u9[i]);}
  CI WB[4][4];for(int i=0;i<4;i++)for(int j=0;j<4;j++)WB[i][j]=z;double trWB;
  if(tyB=='p'){outer(WB,I(1),v8);outer(WB,I(1),v9);trWB=2;}
  else{I cb=Icos(c[3]/2),sb=Isin(c[3]/2);CI wt[4],wb[4];for(int i=0;i<4;i++){wt[i]=sc(cb,v9[i])+sc(sb,v8[i]);wb[i]=sc(cb,v8[i])-sc(sb,v9[i]);}
    outer(WB,I(1),wt);outer(WB,I(-1),wb);trWB=0;}
  for(int wi=0;wi<3;wi++){for(int i=0;i<4;i++)for(int j=0;j<4;j++)P.W[wi][i][j]=WB[i][j];outer(P.W[wi],I((double)S),top);if(WV[wi]!=0)outer(P.W[wi],I(WV[wi]),bot);
    P.off[wi]=(S+WV[wi])/4+trWB/4;}
  // perturbation bounds: tr(Delta)_+ = ||Delta||_1/2 (traces fixed); ||ee*-e'e'*||_1 <= 2 d_FS(e,e'); FS speeds: t 1/2, phi |sin t|/2, b8,b9 <= 1
  double St=(B.lo[2]<=PI/2+1e-14&&B.hi[2]>=PI/2-1e-14)?1:std::max(std::sin(B.lo[2]),std::sin(B.hi[2]))+1e-14;
  I hb=I(h[0])+I(h[1]),r2=Isqrt(I(2));I eB=tyB=='p'?hb:I(h[3])+r2*hb;
  for(int wi=0;wi<3;wi++){I ew;if(WV[wi]==S)ew=hb;else if(WV[wi]==0)ew=I(.5)*(I(h[2])+I(St)*I(h[4]))+hb;else ew=I(h[2])+I(St)*I(h[4])+r2*hb;P.err[wi]=(ew+eB).hi;}
  for(int j=0;j<2;j++){I a=I(kl[j].lo)*(I(1)+I(kl[j].lo));P.lamlo[2*j]=a.lo;P.lamlo[2*j+1]=-qm[j];double k=std::cos(2*c[j]);P.lc[2*j]=k*(1+k);P.lc[2*j+1]=-k*(1-k);}
  P.e[0]=4*h[0];P.e[1]=4*h[1];P.e[2]=2*h[2];P.e[3]=2*h[3];P.e[4]=1.5*St*h[4];
  return 0;}
static void midM(const Pre&P,int wi,double mu,C M[4][4]){for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]=C((P.W[wi][i][j].re.lo+P.W[wi][i][j].re.hi)/2,(P.W[wi][i][j].im.lo+P.W[wi][i][j].im.hi)/2);for(int i=0;i<4;i++)M[i][i]-=mu*P.lamlo[i];}
static const double LG[]={0,.25,.5,.75,1,1.25,1.5,2,3,5};static const int NL=10;
static double valF(const Pre&P,double mu,double*lamOut){
  double F[3];for(int wi=0;wi<3;wi++){C M[4][4],V[4][4];double D[4],s=0;midM(P,wi,mu,M);eig4(M,V,D);for(int i=0;i<4;i++)if(D[i]>0)s+=D[i];F[wi]=s-mu/4-P.off[wi]+P.err[wi];}
  double F0=F[1],dl=std::max(0.,std::max(F[0]-F0,F[2]-F0)),d2=dl*dl,Bm=std::max(std::fabs(P.h2.lo),std::fabs(P.h2.hi));const int N=150;double mx[NL];for(int l=0;l<NL;l++)mx[l]=-1e9;
  for(int i=0;i<N;i++){double ea=P.emax*i/N,eb=P.emax*(i+1)/N,c2=.75*eb;double Am=std::max(std::fabs(P.h1.lo+.75*ea),std::fabs(P.h1.hi+.75*eb));
    double PHI=std::max(Am+std::sqrt(Bm*Bm+c2),Bm+std::sqrt(Am*Am+c2)),Cp=F0+std::sqrt(d2+c2)-.75*mu*ea;
    for(int l=0;l<NL;l++){double t=LG[l]*(PHI-7./12)+Cp-7./6;if(t>mx[l])mx[l]=t;}}
  double best=1e9;for(int l=0;l<NL;l++)if(mx[l]<best){best=mx[l];*lamOut=LG[l];}return best;}
static double FBAR[3];
static bool certify(const Pre&P,double mu,double lam){
  double F[3];
  for(int wi=0;wi<3;wi++){C M[4][4],V[4][4];double D[4];midM(P,wi,mu,M);eig4(M,V,D);const double ep=2e-6;C Z[4][4];
    for(int i=0;i<4;i++)for(int j=0;j<=i;j++){C zz=0;for(int k=0;k<4;k++)if(D[k]>0)zz+=V[i][k]*D[k]*std::conj(V[j][k]);if(i==j)zz=C(zz.real()+ep,0);Z[i][j]=zz;Z[j][i]=std::conj(zz);}
    CI A[4][4],Bm[4][4];for(int i=0;i<4;i++)for(int j=0;j<4;j++){CI zz={I(Z[i][j].real()),I(Z[i][j].imag())};A[i][j]=zz;Bm[i][j]=zz-P.W[wi][i][j];if(i==j)Bm[i][j].re=Bm[i][j].re+I(mu)*I(P.lamlo[i]);}
    if(!posdef(A)||!posdef(Bm))return false;
    I t=I(Z[0][0].real())+I(Z[1][1].real())+I(Z[2][2].real())+I(Z[3][3].real())-I(mu)*I(.25)-I(P.off[wi])+I(P.err[wi]);F[wi]=t.hi;}
  I F0=I(F[1]),d1=I(F[0])-F0,d2=I(F[2])-F0;double dl=std::max(0.,std::max(d1.hi,d2.hi));I del2=sqr(I(dl));I sev=I(7)*inv(I(12))*(I(2)+I(lam));
  const int NC=64,NS=16;
  for(int i=0;i<NC;i++){double ea=i?P.emax*i/NC:0,eb=(i==NC-1)?P.emax:P.emax*(i+1)/NC;
    I tot=I(lam)*phiPiece(P,ea,eb)+F0+Isqrt(del2+I(.75)*I(eb))-I(.75)*I(mu)*I(ea)-sev;if(tot.hi<=0)continue;
    for(int q=0;q<NS;q++){double sa=q?ea+(eb-ea)*q/NS:ea,sb=(q==NS-1)?eb:ea+(eb-ea)*(q+1)/NS;
      I t2=I(lam)*phiPiece(P,sa,sb)+F0+Isqrt(del2+I(.75)*I(sb))-I(.75)*I(mu)*I(sa)-sev;if(t2.hi>0)return false;}}
  for(int wi=0;wi<3;wi++)FBAR[wi]=F[wi];
  return true;}
// soundness sampler: exact (float) F_0 at random points of a certified box must be <= Fbar(w)
static std::mt19937_64 rng(12345);static long nsamp=0,nviol=0;static double worst=-1e9;
static double F0point(const double*x,int wi,double mu){
  double k8=std::cos(2*x[0]),k9=std::cos(2*x[1]);C u8[4]={std::cos(x[0]),std::sin(x[0]),0,0},u9[4]={0,0,std::cos(x[1]),std::sin(x[1])},v8[4]={std::cos(x[0]),-std::sin(x[0]),0,0},v9[4]={0,0,std::cos(x[1]),-std::sin(x[1])};
  C f=std::polar(1.,x[4]);C top[4],bot[4];for(int i=0;i<4;i++){top[i]=std::cos(x[2]/2)*u9[i]+std::sin(x[2]/2)*f*u8[i];bot[i]=std::cos(x[2]/2)*f*u8[i]-std::sin(x[2]/2)*u9[i];}
  C M[4][4];double trWB=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]=(double)S*top[i]*std::conj(top[j])+WV[wi]*bot[i]*std::conj(bot[j]);
  if(tyB=='p'){for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]+=v8[i]*std::conj(v8[j])+v9[i]*std::conj(v9[j]);trWB=2;}
  else{C wt[4],wb[4];for(int i=0;i<4;i++){wt[i]=std::cos(x[3]/2)*v9[i]+std::sin(x[3]/2)*v8[i];wb[i]=std::cos(x[3]/2)*v8[i]-std::sin(x[3]/2)*v9[i];}
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]+=wt[i]*std::conj(wt[j])-wb[i]*std::conj(wb[j]);}
  double lam[4]={k8*(1+k8),-k8*(1-k8),k9*(1+k9),-k9*(1-k9)};for(int i=0;i<4;i++)M[i][i]-=mu*lam[i];
  C V[4][4];double D[4],s=0;eig4(M,V,D);for(int i=0;i<4;i++)if(D[i]>0)s+=D[i];return s-mu/4-(S+WV[wi])/4-trWB/4;}
static void sample(const Box&B,double mu){std::uniform_real_distribution<double>U(0,1);
  for(int r=0;r<4;r++){double x[5];for(int d=0;d<5;d++)x[d]=B.lo[d]+(B.hi[d]-B.lo[d])*U(rng);
    for(int wi=0;wi<3;wi++){double v=F0point(x,wi,mu)-FBAR[wi];nsamp++;worst=std::max(worst,v);if(v>1e-12)nviol++;}}}
int main(int argc,char**argv){
  S=atoi(argv[1]);tyB=argv[2][0];double tmax=atof(argv[3]);int stest=argc>4?atoi(argv[4]):0;double tg=-1e-5;
  std::vector<Box> st;int nb=tyB=='r'?4:1,np=tyB=='r'?4:1;int nn[5]={10,10,4,nb,np};
  for(int i=0;i<10;i++)for(int j=0;j<10;j++)for(int a=0;a<4;a++)for(int b=0;b<nb;b++)for(int p=0;p<np;p++){Box B;int id[5]={i,j,a,b,p};
    for(int d=0;d<5;d++){double L=d<2?PI/4:PI;if(nn[d]==1&&d>=3){B.lo[d]=B.hi[d]=0;continue;}B.lo[d]=L*id[d]/nn[d];B.hi[d]=L*(id[d]+1)/nn[d];if(id[d]+1==nn[d])B.hi[d]=L+1e-15;}B.mu=3;st.push_back(B);}
  long cnt=0,cert=0,dr[4]={0,0,0,0},fail=0;double maxmu=0;int lamh[NL]={0};clock_t t0=clock();
  int rank=argc>5?atoi(argv[5]):0,npr=argc>6?atoi(argv[6]):1;std::vector<Box> init=st;st.clear();long ninit=0,done=0;
  int rev=argc>7?atoi(argv[7]):0;size_t from=argc>8?atol(argv[8]):0;for(size_t jb=0;jb<init.size();jb++){size_t ib=rev?init.size()-1-jb:jb;if((long)(ib%npr)!=rank)continue;if(!rev&&ib<from)continue;if(argc>9&&ib>=(size_t)atol(argv[9]))continue;ninit++;st.push_back(init[ib]);
  while(!st.empty()){Box B=st.back();st.pop_back();cnt++;
    if((cnt&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tmax){printf("s=%+d WB=%c part %d/%d: TIME LIMIT boxes %ld certified %ld; initial boxes completed %ld (all assigned indices %s %zu, start %zu), assigned %ld of %zu\n",S,tyB,rank,npr,cnt,cert,done,rev?">":"<",ib,from,ninit,init.size());return 1;}
    Pre P;int rc=prep(B,P);if(rc){dr[rc]++;continue;}
    double lam,bl,best=valF(P,B.mu,&bl),bm=B.mu;
    if(best>tg){double step=1.5;int dir=0;double l1,l2,f1=valF(P,bm*step,&l1),f2=valF(P,bm/step,&l2),b0=bm;if(f1<best){best=f1;bm=b0*step;dir=1;bl=l1;}if(f2<best){best=f2;bm=b0/step;dir=-1;bl=l2;}
      while(dir&&best>tg&&bm<2000&&bm>1e-3){double mm=dir>0?bm*step:bm/step,g=valF(P,mm,&lam);if(g<best){best=g;bm=mm;bl=lam;}else break;}
      for(int k=0;k<3&&best>tg;k++){step=std::sqrt(step);double a=valF(P,bm*step,&l1),b=valF(P,bm/step,&l2),b1=bm;if(a<best){best=a;bm=b1*step;bl=l1;}if(b<best){best=b;bm=b1/step;bl=l2;}}}
    if(best<=tg){if(certify(P,bm,bl)){cert++;maxmu=std::max(maxmu,bm);for(int l=0;l<NL;l++)if(LG[l]==bl)lamh[l]++;if(stest&&(cert%stest)==0)sample(B,bm);continue;}fail++;}
    double e[5];for(int d=0;d<5;d++)e[d]=P.e[d];for(int j=0;j<2;j++)e[j]+=bm*(std::fabs(P.lc[2*j]-P.lamlo[2*j])+std::fabs(P.lc[2*j+1]-P.lamlo[2*j+1]));
    int d=std::max_element(e,e+5)-e;double md=(B.lo[d]+B.hi[d])/2;if(!(md>B.lo[d]&&md<B.hi[d])){printf("cannot split\n");return 2;}
    Box B1=B,B2=B;B1.hi[d]=md;B2.lo[d]=md;B1.mu=B2.mu=bm;st.push_back(B1);st.push_back(B2);}
  done++;}
  printf("part %d/%d (%ld initial boxes of %zu, order %s, from %zu, to %s): ",rank,npr,ninit,init.size(),rev?"reverse":"forward",from,argc>9?argv[9]:"end");
  printf("m=1 s=%+d WB=%c: PROVED (interval arithmetic) boxes %ld, certified %ld, dropped eps-infeasible %ld, symmetry %ld, D_AB<=7/12 %ld, interval check failed+split %ld, max mu %.2f, %.1fs\n",
    S,tyB,cnt,cert,dr[1],dr[2],dr[3],fail,maxmu,(double)(clock()-t0)/CLOCKS_PER_SEC);
  printf("  lambda histogram:");for(int l=0;l<NL;l++)printf(" %g:%d",LG[l],lamh[l]);printf("\n");
  if(stest)printf("  soundness sampler: %ld samples (4 random points x 3 w per sampled certified box), violations %ld, max F0(point)-Fbar = %.3e\n",nsamp,nviol,worst);
  return 0;}
