// Referee's independent branch and bound for RK2-TAIL3, RK2-TAIL2, RK2-TAILSUM (own code, own parametrisation).
// Parameters: b8, b9 in [0,pi/4] (k_j = cos 2b_j, so k8<=k9 <=> b8>=b9), tA, tB, ph in [0,pi].
// Basis (p8,m8,p9,m9); u_j = cos b_j p_j + sin b_j m_j, v_j = cos b_j p_j - sin b_j m_j;
// Lam = diag(k8(1+k8), -k8(1-k8), k9(1+k9), -k9(1-k9)).
// For every mu >= 0:  D_AC [+ D_BC] <= tr(W_A [+ W_B] - mu Lam)_+ - mu/4 - (tr W_A [+ tr W_B])/4.
// Box bound: W at the box centre, Lam replaced by a diagonal lower bound, plus half trace norms of the changes of W:
//   per reflection  dt + max|sin t| dph,  per operator  sqrt2*sqrt(db8^2+db9^2).
// tr(M)_+ is bounded a posteriori: M ~ V D V* (complex Jacobi), tr(M)_+ <= sum d_i^+ |v_i|^2 + 2 |M - V D V*|_F,
// and 1e-8 is added for the rounding of the remaining (< 2000) double operations on numbers of size < 1e3.
// usage: ref_bb mode tau target tyA tyB [seconds]   mode: 3 = TAIL3 (D_AC+D_BC), 2 = TAIL2 (D_AC only), S = TAILSUM (adds max D_AB)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <complex>
#include <algorithm>
#include <ctime>
typedef std::complex<double> C; const double PI=3.14159265358979323846;
struct Box{double lo[5],hi[5],mu;};
static double maxres=0,maxmu=0;
static double trplus(C M[4][4]){            // rigorous upper bound of tr(M)_+
  C A[4][4],V[4][4]; double nrm=0;
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){A[i][j]=M[i][j];V[i][j]=(i==j);nrm+=std::norm(M[i][j]);}
  for(int sw=0;sw<30;sw++){
    double off=0; for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)off+=std::norm(A[i][j]);
    if(off<1e-30*nrm+1e-300)break;
    for(int p=0;p<4;p++)for(int q=p+1;q<4;q++){
      double g=std::abs(A[p][q]); if(g<1e-300)continue;
      C e=A[p][q]/g; double th=(A[q][q].real()-A[p][p].real())/(2*g);
      double t=(th>=0?1.:-1.)/(std::fabs(th)+std::sqrt(th*th+1)),c=1/std::sqrt(t*t+1),s=t*c;
      // columns: p' = c p - s conj(e) q ,  q' = s e p + c q
      for(int k=0;k<4;k++){C x=A[k][p],y=A[k][q];A[k][p]=c*x-s*std::conj(e)*y;A[k][q]=s*e*x+c*y;
                           x=V[k][p];y=V[k][q];V[k][p]=c*x-s*std::conj(e)*y;V[k][q]=s*e*x+c*y;}
      for(int k=0;k<4;k++){C x=A[p][k],y=A[q][k];A[p][k]=c*x-s*e*y;A[q][k]=s*std::conj(e)*x+c*y;}
    }
  }
  double r=0,sum=0; 
  for(int i=0;i<4;i++)for(int j=0;j<4;j++){C z=M[i][j];for(int k=0;k<4;k++)z-=V[i][k]*A[k][k].real()*std::conj(V[j][k]);r+=std::norm(z);}
  for(int k=0;k<4;k++){double d=A[k][k].real();if(d>0){double n=0;for(int i=0;i<4;i++)n+=std::norm(V[i][k]);sum+=d*n;}}
  r=std::sqrt(r); if(r>maxres)maxres=r;
  return sum+2*r+1e-8;
}
static char tyA,tyB,mode; static double tau_,target;
static inline double Dk(double k){return std::fabs(k*k-.25);}
static inline double q(double k){return k*(1-k);}
struct Pre{C W[4][4];double lam[4],lc[4],err,off,dmax,e[5];};
static void addW(C W[4][4],char ty,const double*u8,const double*u9,double t,C f){
  if(ty=='r'){C top[4],bot[4];for(int i=0;i<4;i++){top[i]=std::cos(t/2)*u9[i]+f*std::sin(t/2)*u8[i];bot[i]=f*std::cos(t/2)*u8[i]-std::sin(t/2)*u9[i];}
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)W[i][j]+=top[i]*std::conj(top[j])-bot[i]*std::conj(bot[j]);}
  else{double s=ty=='p'?1:-1;for(int i=0;i<4;i++)for(int j=0;j<4;j++)W[i][j]+=s*(u8[i]*u8[j]+u9[i]*u9[j]);}
}
static bool prep(const Box&B,Pre&P){         // false if the box contains no admissible point
  double kl[2],kh[2]; for(int j=0;j<2;j++){kl[j]=std::cos(2*B.hi[j])-1e-15;kh[j]=std::cos(2*B.lo[j])+1e-15; if(kl[j]<0)kl[j]=0; if(kh[j]>1)kh[j]=1;}
  double qm[2]; for(int j=0;j<2;j++)qm[j]=(kl[j]<=.5&&kh[j]>=.5)?.25:std::max(q(kl[j]),q(kh[j]));
  P.dmax=std::max(Dk(kl[0]),Dk(kh[0]))+std::max(Dk(kl[1]),Dk(kh[1]));
  if(P.dmax<tau_-1e-12||qm[0]+qm[1]<.25-1e-12||kl[0]>kh[1]+1e-15)return false;
  double c[5],h[5];for(int j=0;j<5;j++){c[j]=(B.lo[j]+B.hi[j])/2;h[j]=(B.hi[j]-B.lo[j])/2;}
  double c8=std::cos(c[0]),s8=std::sin(c[0]),c9=std::cos(c[1]),s9=std::sin(c[1]);
  double u8[4]={c8,s8,0,0},u9[4]={0,0,c9,s9},v8[4]={c8,-s8,0,0},v9[4]={0,0,c9,-s9};
  for(int i=0;i<4;i++)for(int j=0;j<4;j++)P.W[i][j]=0;
  int nop=mode=='2'?1:2; double sq=std::sqrt(2.)*std::sqrt(h[0]*h[0]+h[1]*h[1]);
  P.err=nop*sq;P.off=0;for(int j=0;j<5;j++)P.e[j]=0; P.e[0]=nop*std::sqrt(2.)*h[0];P.e[1]=nop*std::sqrt(2.)*h[1];
  addW(P.W,tyA,u8,u9,c[2],std::polar(1.,c[4])); P.off+=tyA=='p'?.5:tyA=='m'?-.5:0;
  if(tyA=='r'){double sm=(B.lo[2]<=PI/2&&B.hi[2]>=PI/2)?1:std::max(std::sin(B.lo[2]),std::sin(B.hi[2])); P.e[2]=h[2];P.e[4]=sm*h[4];P.err+=h[2]+sm*h[4];}
  if(nop==2){addW(P.W,tyB,v8,v9,c[3],C(1)); P.off+=tyB=='p'?.5:tyB=='m'?-.5:0; if(tyB=='r'){P.e[3]=h[3];P.err+=h[3];}}
  P.lam[0]=kl[0]*(1+kl[0]);P.lam[1]=-qm[0];P.lam[2]=kl[1]*(1+kl[1]);P.lam[3]=-qm[1];
  for(int j=0;j<2;j++){double k=std::cos(2*c[j]);P.lc[2*j]=k*(1+k);P.lc[2*j+1]=-q(k);}
  if(mode=='S'){P.e[0]+=2*h[0];P.e[1]+=2*h[1];}
  return true;
}
static double val(const Pre&P,double mu){C M[4][4];for(int i=0;i<4;i++)for(int j=0;j<4;j++)M[i][j]=P.W[i][j];
  for(int i=0;i<4;i++)M[i][i]-=mu*P.lam[i];
  return trplus(M)-mu/4-P.off+P.err+(mode=='S'?P.dmax:0);}
int main(int argc,char**argv){
  mode=argv[1][0];tau_=atof(argv[2]);target=atof(argv[3]);tyA=argv[4][0];tyB=argv[5][0];double tmax=argc>6?atof(argv[6]):60;
  std::vector<Box> st; int n8=10,n9=10,na=tyA=='r'?4:1,nb=(mode!='2'&&tyB=='r')?4:1,np=(na>1&&nb>1)?4:1;
  for(int i=0;i<n8;i++)for(int j=0;j<n9;j++)for(int a=0;a<na;a++)for(int b=0;b<nb;b++)for(int p=0;p<np;p++){Box B;double w=PI/4;
    int id[5]={i,j,a,b,p},nn[5]={n8,n9,na,nb,np};for(int d=0;d<5;d++){double L=d<2?w:(nn[d]>1?PI:0);B.lo[d]=L*id[d]/nn[d];B.hi[d]=L*(id[d]+1)/nn[d];if(nn[d]==1&&d>=2)B.lo[d]=B.hi[d]=0;}
    B.hi[0]=std::min(B.hi[0],w+1e-15);B.mu=1;st.push_back(B);}
  long cnt=0,cert=0,inf=0,evals=0;double worst=-9;clock_t t0=clock();size_t maxst=0;
  while(!st.empty()){Box B=st.back();st.pop_back();cnt++;Pre P;if(!prep(B,P)){inf++;continue;}
    double best=1e9,bm=B.mu;                       // convex in mu: bracketing search on log mu, early exit
    double m=B.mu,f=val(P,m);evals++;best=f;bm=m;
    if(best>target){double step=1.6;int dir=0;
      double f1=val(P,m*step),f2=val(P,m/step);evals+=2;if(f1<best){best=f1;bm=m*step;dir=1;}if(f2<best){best=f2;bm=m/step;dir=-1;}
      while(dir&&best>target&&bm<2000&&bm>1e-4){double mm=dir>0?bm*step:bm/step;double g=val(P,mm);evals++;if(g<best){best=g;bm=mm;}else break;}
      for(int k=0;k<3&&best>target;k++){step=std::sqrt(step);double a=val(P,bm*step),b=val(P,bm/step);evals+=2;double b0=bm;if(a<best){best=a;bm=b0*step;}if(b<best){best=b;bm=b0/step;}}
      if(best>target){double g=val(P,0);evals++;if(g<best){best=g;bm=1e-3;}}
    }
    if(best<=target){cert++;worst=std::max(worst,best);maxmu=std::max(maxmu,bm);continue;}
    double e[5];for(int d=0;d<5;d++)e[d]=P.e[d];for(int j=0;j<2;j++)e[j]+=bm*(std::fabs(P.lc[2*j]-P.lam[2*j])+std::fabs(P.lc[2*j+1]-P.lam[2*j+1]));
    int d=std::max_element(e,e+5)-e; double md=(B.lo[d]+B.hi[d])/2;Box B1=B,B2=B;B1.hi[d]=md;B2.lo[d]=md;B1.mu=B2.mu=bm;st.push_back(B1);st.push_back(B2);maxst=std::max(maxst,st.size());
    if((cnt&1023)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tmax){printf("mode %c tau %.4f target %.5f (%c,%c): TIME LIMIT, boxes %ld certified %ld, smallest open box widths %.2e %.2e %.2e %.2e %.2e\n",mode,tau_,target,tyA,tyB,cnt,cert,B.hi[0]-B.lo[0],B.hi[1]-B.lo[1],B.hi[2]-B.lo[2],B.hi[3]-B.lo[3],B.hi[4]-B.lo[4]);return 1;}
  }
  printf("mode %c tau %.4f target %.5f (%c,%c): CLOSED, boxes %ld (certified %ld, infeasible %ld), evals %ld, worst %.6f, max mu %.1f, max residual %.1e, %.1fs\n",mode,tau_,target,tyA,tyB,cnt,cert,inf,evals,worst,maxmu,maxres,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
