// Referee: RIGOROUS (interval arithmetic) version of ref_bb.cpp for RK2-TAIL3 (mode 3), RK2-TAIL2 (mode 2), RK2-TAILSUM (mode S).
// The double-precision search only proposes, for each box, a multiplier mu and a Hermitian 4x4 matrix Z (doubles).  A box is accepted only if
// interval arithmetic proves  Z > 0,  Z - M > 0  (interval LDL*, all pivots > 0)  and  tr Z - mu/4 - offset + errors [+ max D_AB] <= target,
// where M = W_A(centre) [+ W_B(centre)] - mu*Lam_low; then tr(M)_+ <= tr Z.  Boxes are dropped only if intervals prove D_AB < tau, or
// k8(1-k8)+k9(1-k9) < 1/4, or k8 > k9.  Only assumption on the library: |cos|,|sin|,sqrt of glibc have error < 4e-16.
// compile: g++ -O2 -ffp-contract=off ; usage: ref_bb_iv mode tauNum tauDen targetNum targetDen tyA tyB [seconds]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <complex>
#include <algorithm>
#include <ctime>
typedef std::complex<double> C; static const double PI=3.14159265358979323846,EPS=2.220446049250313e-16;
static inline double dn(double x){return x-(std::fabs(x)*EPS+1e-300);} static inline double up(double x){return x+(std::fabs(x)*EPS+1e-300);}
struct I{double lo,hi;I(double a=0):lo(a),hi(a){}I(double a,double b):lo(a),hi(b){}};
static inline I operator+(I a,I b){return I(dn(a.lo+b.lo),up(a.hi+b.hi));} static inline I operator-(I a,I b){return I(dn(a.lo-b.hi),up(a.hi-b.lo));}
static inline I operator-(I a){return I(-a.hi,-a.lo);}
static inline I operator*(I a,I b){double p=a.lo*b.lo,q=a.lo*b.hi,r=a.hi*b.lo,s=a.hi*b.hi;return I(dn(std::min(std::min(p,q),std::min(r,s))),up(std::max(std::max(p,q),std::max(r,s))));}
static inline I inv(I d){return I(dn(1/d.hi),up(1/d.lo));}                       // d.lo > 0
static inline I sqr(I a){double m=(a.lo<=0&&a.hi>=0)?0:std::min(a.lo*a.lo,a.hi*a.hi);return I(std::max(0.,dn(m)),up(std::max(a.lo*a.lo,a.hi*a.hi)));}
static inline I Isqrt(I a){return I(std::max(0.,dn(std::sqrt(std::max(0.,a.lo)))-4e-16),up(std::sqrt(a.hi))+4e-16);}
static inline I Icos(double x){double c=std::cos(x);return I(c-4.5e-16,c+4.5e-16);} static inline I Isin(double x){double s=std::sin(x);return I(s-4.5e-16,s+4.5e-16);}
struct CI{I re,im;}; static inline CI operator+(CI a,CI b){return {a.re+b.re,a.im+b.im};} static inline CI operator-(CI a,CI b){return {a.re-b.re,a.im-b.im};}
static inline CI operator*(CI a,CI b){return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re};} static inline CI conj(CI a){return {a.re,-a.im};}
static inline CI sc(I s,CI a){return {s*a.re,s*a.im};}
static bool posdef(CI M[4][4]){               // interval LDL*: true only if every Hermitian matrix in M is positive definite
  for(int k=0;k<4;k++){I d=M[k][k].re;if(!(d.lo>0))return false;I di=inv(d);
    for(int r=k+1;r<4;r++)for(int c=k+1;c<=r;c++){CI t=sc(di,M[r][k]*conj(M[c][k]));M[r][c]=M[r][c]-t;}}
  return true;}
struct Box{double lo[5],hi[5],mu;};
static char tyA,tyB,mode;static I tau_,target;static double maxmu=0;
static void eig4(C M[4][4],C V[4][4],double*D){C A[4][4];double nrm=0;
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){A[i][j]=M[i][j];V[i][j]=(i==j);nrm+=std::norm(M[i][j]);}
  for(int sw=0;sw<30;sw++){double off=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)off+=std::norm(A[i][j]);if(off<1e-28*nrm+1e-300)break;
    for(int p=0;p<4;p++)for(int q=p+1;q<4;q++){double g=std::abs(A[p][q]);if(g<1e-300)continue;C e=A[p][q]/g;double th=(A[q][q].real()-A[p][p].real())/(2*g);
      double t=(th>=0?1.:-1.)/(std::fabs(th)+std::sqrt(th*th+1)),c=1/std::sqrt(t*t+1),s=t*c;
      for(int k=0;k<4;k++){C x=A[k][p],y=A[k][q];A[k][p]=c*x-s*std::conj(e)*y;A[k][q]=s*e*x+c*y;x=V[k][p];y=V[k][q];V[k][p]=c*x-s*std::conj(e)*y;V[k][q]=s*e*x+c*y;}
      for(int k=0;k<4;k++){C x=A[p][k],y=A[q][k];A[p][k]=c*x-s*e*y;A[q][k]=s*std::conj(e)*x+c*y;}}}
  for(int i=0;i<4;i++)D[i]=A[i][i].real();}
static inline I Dk(I k){I a=sqr(k)-I(.25);double m=std::max(std::fabs(a.lo),std::fabs(a.hi));return I(0,m);}   // only .hi is used
static inline I qf(I k){return k*(I(1)-k);}
struct Pre{CI W[4][4];double lamlo[4],lc[4];double err,off,dmax,e[5];};
static void addW(CI W[4][4],char ty,CI*u8,CI*u9,double t,double ph){
  if(ty=='r'){I ct=Icos(t/2),st=Isin(t/2);CI f={Icos(ph),Isin(ph)};CI top[4],bot[4];
    for(int i=0;i<4;i++){top[i]=sc(ct,u9[i])+sc(st,f*u8[i]);bot[i]=sc(ct,f*u8[i])-sc(st,u9[i]);}
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)W[i][j]=W[i][j]+top[i]*conj(top[j])-bot[i]*conj(bot[j]);}
  else for(int i=0;i<4;i++)for(int j=0;j<4;j++){CI z=u8[i]*conj(u8[j])+u9[i]*conj(u9[j]);W[i][j]=ty=='p'?W[i][j]+z:W[i][j]-z;}}
static bool prep(const Box&B,Pre&P){
  I kl[2],kh[2];double qm[2];
  for(int j=0;j<2;j++){kl[j]=Icos(2*B.hi[j]);kh[j]=Icos(2*B.lo[j]);if(kl[j].lo<0)kl[j].lo=0;if(kl[j].hi<0)kl[j].hi=0;if(kh[j].hi>1)kh[j].hi=1;
    qm[j]=(kl[j].lo<=.5&&kh[j].hi>=.5)?.25:std::max(qf(I(kl[j].lo)).hi,qf(I(kh[j].hi)).hi);}
  double d8=std::max(Dk(I(kl[0].lo)).hi,Dk(I(kh[0].hi)).hi),d9=std::max(Dk(I(kl[1].lo)).hi,Dk(I(kh[1].hi)).hi);P.dmax=up(d8+d9);
  if(P.dmax<tau_.lo||up(qm[0]+qm[1])<.25||kl[0].lo>kh[1].hi)return false;
  double c[5],h[5];for(int j=0;j<5;j++){c[j]=(B.lo[j]+B.hi[j])/2;h[j]=up(std::max(up(B.hi[j]-c[j]),up(c[j]-B.lo[j])));if(h[j]<1e-290)h[j]=0;}
  I c8=Icos(c[0]),s8=Isin(c[0]),c9=Icos(c[1]),s9=Isin(c[1]);CI z={I(0),I(0)};
  CI u8[4]={{c8,I(0)},{s8,I(0)},z,z},u9[4]={z,z,{c9,I(0)},{s9,I(0)}},v8[4]={{c8,I(0)},{-s8,I(0)},z,z},v9[4]={z,z,{c9,I(0)},{-s9,I(0)}};
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)P.W[i][j]=z;
  int nop=mode=='2'?1:2;I er=I(nop)*Isqrt(I(2)*(sqr(I(h[0]))+sqr(I(h[1]))));P.off=0;for(int j=0;j<5;j++)P.e[j]=0;P.e[0]=nop*std::sqrt(2.)*h[0];P.e[1]=nop*std::sqrt(2.)*h[1];
  addW(P.W,tyA,u8,u9,c[2],c[4]);P.off+=tyA=='p'?.5:tyA=='m'?-.5:0;
  if(tyA=='r'){double sm=(B.lo[2]<=PI/2+1e-14&&B.hi[2]>=PI/2-1e-14)?1:std::max(std::sin(B.lo[2]),std::sin(B.hi[2]))+1e-14;P.e[2]=h[2];P.e[4]=sm*h[4];er=er+I(h[2])+I(sm)*I(h[4]);}
  if(nop==2){addW(P.W,tyB,v8,v9,c[3],0);P.off+=tyB=='p'?.5:tyB=='m'?-.5:0;if(tyB=='r'){P.e[3]=h[3];er=er+I(h[3]);}}
  P.err=er.hi;
  for(int j=0;j<2;j++){I a=I(kl[j].lo)*(I(1)+I(kl[j].lo));P.lamlo[2*j]=a.lo;P.lamlo[2*j+1]=-qm[j];double k=std::cos(2*c[j]);P.lc[2*j]=k*(1+k);P.lc[2*j+1]=-k*(1-k);}
  if(mode=='S'){P.e[0]+=2*h[0];P.e[1]+=2*h[1];}
  return true;}
static void midM(const Pre&P,double mu,C M[4][4]){for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]=C((P.W[i][j].re.lo+P.W[i][j].re.hi)/2,(P.W[i][j].im.lo+P.W[i][j].im.hi)/2);for(int i=0;i<4;i++)M[i][i]-=mu*P.lamlo[i];}
static double val(const Pre&P,double mu){C M[4][4],V[4][4];double D[4],s=0;midM(P,mu,M);eig4(M,V,D);for(int i=0;i<4;i++)if(D[i]>0)s+=D[i];return s-mu/4-P.off+P.err+(mode=='S'?P.dmax:0);}
static bool certify(const Pre&P,double mu){
  C M[4][4],V[4][4];double D[4];midM(P,mu,M);eig4(M,V,D);const double eps=2e-6;C Z[4][4];
  for(int i=0;i<4;i++)for(int j=0;j<=i;j++){C z=0;for(int k=0;k<4;k++)if(D[k]>0)z+=V[i][k]*D[k]*std::conj(V[j][k]);if(i==j)z=C(z.real()+eps,0);Z[i][j]=z;Z[j][i]=std::conj(z);}
  CI A[4][4],B[4][4];for(int i=0;i<4;i++)for(int j=0;j<4;j++){CI z={I(Z[i][j].real()),I(Z[i][j].imag())};A[i][j]=z;B[i][j]=z-P.W[i][j];if(i==j)B[i][j].re=B[i][j].re+I(mu)*I(P.lamlo[i]);}
  if(!posdef(A)||!posdef(B))return false;
  I t=I(Z[0][0].real())+I(Z[1][1].real())+I(Z[2][2].real())+I(Z[3][3].real())-I(mu)*I(.25)-I(P.off)+I(P.err);if(mode=='S')t=t+I(P.dmax);
  return t.hi<=target.lo;}
#ifdef HARNESS   // soundness test: lines 'mode tyA tyB target mu0 lo0 hi0 ... lo4 hi4' -> 1 if some mu (mu0 or a grid value) certifies the box for the target, else 0
int main(){char m,a,b;double tg,m0;while(scanf(" %c %c %c %lf %lf",&m,&a,&b,&tg,&m0)==5){Box B;for(int j=0;j<5;j++)if(scanf("%lf %lf",&B.lo[j],&B.hi[j])!=2)return 1;
  mode=m;tyA=a;tyB=b;target=I(tg);tau_=I(0);Pre P;if(!prep(B,P)){printf("2\n");continue;}int ok=certify(P,m0);for(double mu=1e-3;mu<3000&&!ok;mu*=1.08)ok=certify(P,mu);printf("%d\n",ok);}return 0;}
#else
int main(int argc,char**argv){
  mode=argv[1][0];tau_=I(atof(argv[2]))*inv(I(atof(argv[3])));target=I(atof(argv[4]))*inv(I(atof(argv[5])));tyA=argv[6][0];tyB=argv[7][0];double tmax=argc>8?atof(argv[8]):60,tg=target.lo-1e-5;
  std::vector<Box> st;int na=tyA=='r'?4:1,nb=(mode!='2'&&tyB=='r')?4:1,np=(na>1&&nb>1)?4:1;int nn[5]={10,10,na,nb,np};
  for(int i=0;i<10;i++)for(int j=0;j<10;j++)for(int a=0;a<na;a++)for(int b=0;b<nb;b++)for(int p=0;p<np;p++){Box B;int id[5]={i,j,a,b,p};
    for(int d=0;d<5;d++){double L=d<2?PI/4:PI;if(d>=2&&nn[d]==1){B.lo[d]=B.hi[d]=0;continue;}B.lo[d]=L*id[d]/nn[d];B.hi[d]=L*(id[d]+1)/nn[d];if(id[d]+1==nn[d])B.hi[d]=L+1e-15;}B.mu=1;st.push_back(B);}
  long cnt=0,cert=0,inf=0,fail=0;clock_t t0=clock();
  while(!st.empty()){Box B=st.back();st.pop_back();cnt++;
    if((cnt&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tmax){printf("mode %c (%c,%c) target %s/%s: TIME LIMIT boxes %ld\n",mode,tyA,tyB,argv[4],argv[5],cnt);return 1;}
    Pre P;if(!prep(B,P)){inf++;continue;}
    double best=val(P,B.mu),bm=B.mu;
    if(best>tg){double step=1.6;int dir=0;double f1=val(P,bm*step),f2=val(P,bm/step),b0=bm;if(f1<best){best=f1;bm=b0*step;dir=1;}if(f2<best){best=f2;bm=b0/step;dir=-1;}
      while(dir&&best>tg&&bm<2000&&bm>1e-4){double mm=dir>0?bm*step:bm/step,g=val(P,mm);if(g<best){best=g;bm=mm;}else break;}
      for(int k=0;k<3&&best>tg;k++){step=std::sqrt(step);double a=val(P,bm*step),b=val(P,bm/step),b1=bm;if(a<best){best=a;bm=b1*step;}if(b<best){best=b;bm=b1/step;}}
      if(best>tg){double g=val(P,1e-3);if(g<best){best=g;bm=1e-3;}}}
    if(best<=tg){if(certify(P,bm)){cert++;maxmu=std::max(maxmu,bm);continue;}fail++;}
    double e[5];for(int d=0;d<5;d++)e[d]=P.e[d];for(int j=0;j<2;j++)e[j]+=bm*(std::fabs(P.lc[2*j]-P.lamlo[2*j])+std::fabs(P.lc[2*j+1]-P.lamlo[2*j+1]));
    int d=std::max_element(e,e+5)-e;double md=(B.lo[d]+B.hi[d])/2;if(!(md>B.lo[d]&&md<B.hi[d])){printf("cannot split\n");return 2;}
    Box B1=B,B2=B;B1.hi[d]=md;B2.lo[d]=md;B1.mu=B2.mu=bm;st.push_back(B1);st.push_back(B2);}
  printf("mode %c (%c,%c) tau %s/%s target %s/%s: PROVED (interval arithmetic), boxes %ld, certified %ld, dropped %ld, interval check failed and split %ld, max mu %.1f, %.1fs\n",mode,tyA,tyB,argv[2],argv[3],argv[4],argv[5],cnt,cert,inf,fail,maxmu,(double)(clock()-t0)/CLOCKS_PER_SEC);return 0;}
#endif
