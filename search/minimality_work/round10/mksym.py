"""Build symclimb.cpp: the rule evaluation of rule3.cpp/rule5/rule6 combined with annealing among graphs with a symmetry of prime order."""
import sys
src=open(sys.argv[1]).read(); src=src.replace('int main(int c,char**v)','int main_old(int c,char**v)')
sym=r'''
#include <bits/stdc++.h>
namespace sy{ typedef uint64_t UU; static const int n=30; static const int off[4]={0,10,20,30}; static const UU mask[3]={1023ull,1023ull<<10,1023ull<<20}; struct GG{UU a[30];};
static mt19937_64 Q; static inline unsigned rn(unsigned k){return (unsigned)((Q()>>32)*(UU)k>>32);} static inline double un(){return (Q()>>11)*0x1.0p-53;} static inline int pp(UU x){return __builtin_popcountll(x);}
static vector<vector<pair<int,int>>> orb; static vector<char> good;
static bool has(const GG&g,int o){auto&e=orb[o][0];return g.a[e.first]>>e.second&1;}
static void tog(GG&g,int o){for(auto&e:orb[o]){g.a[e.first]^=1ULL<<e.second;g.a[e.second]^=1ULL<<e.first;}}
static bool fits(GG&g,int o){tog(g,o);bool ok=true;for(auto&e:orb[o])if(g.a[e.first]&g.a[e.second]){ok=false;break;}tog(g,o);return ok;}
static void comp(GG&g){static vector<pair<double,int>> c;while(true){c.clear();for(int o=0;o<(int)orb.size();o++)if(good[o]&&!has(g,o)){auto&e=orb[o][0];if(g.a[e.first]&g.a[e.second])continue;c.push_back({max(pp(g.a[e.first]),pp(g.a[e.second]))+2*un(),o});}sort(c.begin(),c.end());bool any=false;for(auto&q:c)if(fits(g,q.second)){tog(g,q.second);any=true;break;}if(!any)return;}}
static bool maxi(const GG&g){for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(i/10!=j/10&&!(g.a[i]>>j&1)&&!(g.a[i]&g.a[j]))return false;return true;}
static G conv(const GG&g){G h;for(int v=0;v<30;v++)for(int X=0;X<3;X++)h.n[v][X]=g.a[v]>>(10*X)&1023;return h;}
static string setup(){vector<int> p(n);iota(p.begin(),p.end(),0);string d;double u=un();
 if(u<.3){for(int i=0;i<10;i++){p[i]=10+i;p[10+i]=20+i;p[20+i]=i;} if(un()<.5){/* rotation combined with an order-3 shift inside */ } d="rotation";}
 else if(u<.55){int i=rn(3),j=(i+1+rn(2))%3;for(int k=0;k<10;k++){p[off[i]+k]=off[j]+k;p[off[j]+k]=off[i]+k;}int l=3-i-j,c=rn(6);for(int k=0;k<c;k++){p[off[l]+2*k]=off[l]+2*k+1;p[off[l]+2*k+1]=off[l]+2*k;}d="exchange "+to_string(c);}
 else{int pr[]={2,2,3,3,3,5,7};int q=pr[rn(7)];d="order "+to_string(q);int tot=0;for(int X=0;X<3;X++){int c=rn(10/q+1);if(un()<.6)c=10/q;tot+=c;for(int k=0;k<c;k++)for(int t=0;t<q;t++)p[off[X]+q*k+t]=off[X]+q*k+(t+1)%q;d+=" "+to_string(c);}if(!tot)return setup();}
 orb.clear();good.clear();vector<vector<char>> seen(n,vector<char>(n,0));for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(i/10!=j/10&&!seen[i][j]){vector<pair<int,int>> o;int a=i,b=j;while(!seen[min(a,b)][max(a,b)]){seen[min(a,b)][max(a,b)]=1;o.push_back({min(a,b),max(a,b)});a=p[a];b=p[b];}orb.push_back(o);}
 GG z;memset(&z,0,sizeof z);for(int o=0;o<(int)orb.size();o++){good.push_back(1);if(!fits(z,o))good[o]=0;}return d;} }
int main(int c,char**v){ using namespace sy; codes(); types(); basis(); string th=v[1]; double secs=atof(v[2]); Q.seed(atoi(v[3])); int lo=atoi(v[4]),hi=atoi(v[5]); const char*out=v[6]; double keep=atof(v[7]); double T0b=atof(v[8]);
 Lo lo_=initlo(); FILE*f=fopen(th.c_str(),"r"); if(f){ for(double&x:lo_.q) if(fscanf(f,"%lf",&x)!=1) x=0; fclose(f);} Th t; expand(lo_,t);
 auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}; long st=0; map<string,pair<double,G>> best; vector<double> ends; FILE*fo=fopen(out,"a");
 auto val=[&](const GG&g){ if(!maxi(g)) return -1e9; G h=conv(g); for(int q=0;q<30;q++) for(int y=0;y<3;y++) if(y!=q/10){ int z=pc(h.n[q][y]); if(z<1||z>7) return -1e9; } int E=edges(h); double s=value(h,t)-.02*bad(h); if(E<lo) s-=.05*(lo-E); if(E>hi) s-=.05*(E-hi); return s; };
 while(el()<secs){ string d=setup(); int m=orb.size(); if(m<3) continue; GG g; double s=-1e9; for(int k=0;k<60&&s<-1e8;k++){ memset(&g,0,sizeof g); comp(g); s=val(g); } if(s<-1e8) continue; GG bg=g; double bs=-1e9; int L=4000<<rn(3); double T0=T0b*pow(10.,un()*1.2-.6);
  for(int k=0;k<L;k++){ if((k&63)==0&&el()>secs) break; double Tm=T0*pow(.02,(double)k/L); GG h=g; st++; int r=1+(un()<.4)+(un()<.15);
   if(un()<.45){ while(r--){int o=rn(m);for(int q=0;q<60&&!has(h,o);q++)o=rn(m);if(has(h,o))tog(h,o);} }
   else{int o=rn(m);if(!good[o]||has(h,o))continue;tog(h,o);for(int q3=0;q3<200;q3++){int bi=-1,bj=-1,bk=-1;for(auto&e:orb[o]){UU x=h.a[e.first]&h.a[e.second];if(x){bi=e.first;bj=e.second;bk=__builtin_ctzll(x);break;}}if(bi<0)break;int a=(Q()&1)?bi:bj;int q=-1;for(int y=0;y<m&&q<0;y++)if(has(h,y))for(auto&e:orb[y])if((e.first==a&&e.second==bk)||(e.first==bk&&e.second==a)){q=y;break;}if(q<0||q==o)break;tog(h,q);}bool bd=false;for(auto&e:orb[o])if(h.a[e.first]&h.a[e.second])bd=true;if(bd)continue;}
   comp(h); double w=val(h); if(w<-1e8) continue; if(w>=s||un()<exp((w-s)/Tm)){ g=h; s=w; if(w>bs&&!bad(conv(h))){ int E=edges(conv(h)); if(E>=lo&&E<=hi){bs=w;bg=h;} } } }
  if(bs>-1e8){ ends.push_back(bs); G h=conv(bg); if(bs>keep) writeG(fo,h); auto it=best.find(d); if(it==best.end()||it->second.first<bs) best[d]={bs,h}; } }
 fclose(fo); sort(ends.rbegin(),ends.rend()); printf("steps %ld climbs %zu ends:",st,ends.size()); for(size_t i=0;i<ends.size()&&i<12;i++) printf(" %.4f",ends[i]); printf("\n"); vector<pair<double,string>> o; for(auto&p:best) o.push_back({p.second.first,p.first}); sort(o.rbegin(),o.rend()); for(size_t i=0;i<o.size()&&i<8;i++) printf("  %.5f %s edges %d\n",o[i].first,o[i].second.c_str(),edges(best[o[i].second].second)); }
'''
open(sys.argv[2],'w').write(src+sym)
