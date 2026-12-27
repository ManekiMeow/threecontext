// Annealing whose move replaces the whole neighbourhood of one event by a random draw (heat bath) among ALL maximal neighbourhoods allowed by the other 29 events.
// The number of pair types outside the averaged model is part of the objective (weight KAPPA), evaluated lazily but exactly.
// usage: hb TAB CODES STARTFILE|- SEED SECONDS STEPS THIGH TLOW LAM0 MU NU THRESH OUT KAPPA      (temperatures and weights in 1e-6)
#include "core.h"
int main(int c,char**a){ load(a[1],a[2]); vector<G> st; if(string(a[3])!="-")st=readg(a[3]); seedrng(stoull(a[4])*7919+13); double secs=atof(a[5]); long steps=atol(a[6]); double Th=atof(a[7])*1e6,Tl=atof(a[8])*1e6,lam=atof(a[9])*1e6,mu=atof(a[10])*1e6,nu=atof(a[11])*1e6,kap=atof(a[14])*1e6; i64 thr=(i64)(atof(a[12])*1e6)+Z0;
  static double gum[1<<16]; for(auto&x:gum)x=-log(-log(uni())); static Gain gn; static Opt o[1024]; static double Jv[1024]; static i64 Tv[1024]; long evals=0;
  struct Rec{i64 val;int irr,bad;G g;}; unordered_map<i64,Rec> found; auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}; clock_t c0=clock();
  long upd=0,cand=0,chains=0; vector<double> ends; i64 top=LLONG_MIN,topF=LLONG_MIN; long err=0;
  while(el()<secs){ G g; if(st.empty())g=randomstart(); else g=st[rnd(st.size())];
    int E; i64 t=total(g,E); i64 cb=LLONG_MIN; int X=0,no=0; chains++;
    for(long q=0;q<steps;q++){ if((q&255)==0&&el()>secs)break; double fr=(double)q/steps, Tm=Th*pow(Tl/Th,fr), L0=lam*(0.3+0.7*fr), M0=mu*(0.3+0.7*fr);
      if(q%5==0){X=rnd(3); no=closedsets(g,X,o); if(!no)no=closedsets(g,X,o,10,20);}
      int v=10*X+rnd(10),Y=(X+1)%3,Z=(X+2)%3; unsigned p0=g.n[v][Y],q0=g.n[v][Z]; removev(g,v); gn.prep(g,v); i64 base=t-gn(p0,q0); int Er=E-pc(p0)-pc(q0); double bj=-1e300; int bi=-1; i64 bt=0; unsigned r=rnd(65536); upd++; cand+=no;
      for(int i=0;i<no;i++){ i64 tt=base+gn(o[i].p,o[i].q); int e=Er+pc(o[i].p)+pc(o[i].q),n0=N0(tt),ir=IRR(tt); i64 val=VAL(tt);
        if(n0==0&&e==E0&&ir<=40&&val>thr){ auto it=found.find(tt); if(it==found.end()||it->second.bad){ G h=g; insertv(h,v,o[i].p,o[i].q); int bad=badpairs(h); if(it==found.end()){int e2; if(total(h,e2)!=tt||e2!=E0||!valid(h))err++; if(found.size()<400000)found[tt]={val,ir,bad,h};} else if(bad<it->second.bad)it->second={val,ir,bad,h}; if(val>top)top=val; if(!bad&&val>topF)topF=val; } if(val>cb&&(kap<=0||!found[tt].bad))cb=val; }
        Jv[i]=(double)val-L0*n0-M0*abs(e-E0)-(ir>40?nu*(ir-40):0.)+Tm*gum[(r+i)&65535]; Tv[i]=tt; }
      if(kap<=0){ for(int i=0;i<no;i++)if(Jv[i]>bj){bj=Jv[i];bi=i;} }
      else while(true){ int k=-1; double jm=bj; for(int i=0;i<no;i++)if(Jv[i]>jm){jm=Jv[i];k=i;} if(k<0)break; Jv[k]=-1e301; G h=g; insertv(h,v,o[k].p,o[k].q); double j2=jm-kap*badpairs(h); evals++; if(j2>bj){bj=j2;bi=k;} }
      bt=Tv[bi];
      insertv(g,v,o[bi].p,o[bi].q); t=bt; E=Er+pc(o[bi].p)+pc(o[bi].q); }
    ends.push_back(cb==LLONG_MIN?-999:(cb-Z0)*1e-6); }
  sort(ends.rbegin(),ends.rend());
  printf("E %d seconds %.0f (processor %.0f) chains %ld vertex updates %ld neighbourhoods examined %ld (pair-type checks %ld) errors %ld records %zu\n",E0,el(),(double)(clock()-c0)/CLOCKS_PER_SEC,chains,upd,cand,evals,err,found.size());
  printf("best per chain minus z0 (1e-6):"); for(size_t i=0;i<ends.size()&&i<12;i++)printf(" %.3f",ends[i]); printf(" ... median %.3f\n",ends.empty()?0.:ends[ends.size()/2]);
  printf("best minus z0 (1e-6): all graphs %.4f; only allowed pair types %.4f\n",top==LLONG_MIN?-999.:(top-Z0)*1e-6,topF==LLONG_MIN?-999.:(topF-Z0)*1e-6);
  vector<const Rec*> v; long pos=0,posF=0; for(auto&p:found){v.push_back(&p.second); if(p.second.val-Z0>100000){pos++; posF+=!p.second.bad;}} sort(v.begin(),v.end(),[](auto x,auto y){return x->val>y->val;}); printf("distinct statistics above z0+1e-7: %ld, of these with allowed pair types %ld\n",pos,posF);
  FILE*f=fopen(a[13],"w"); long k=0,kF=0; for(auto r:v){ if(k<3000||(!r->bad&&kF<3000)){ fprintf(f,"%.6f %d %d",(r->val-Z0)*1e-6,r->irr,r->bad); printg(f,r->g);} k++; kF+=!r->bad; } fclose(f); }
