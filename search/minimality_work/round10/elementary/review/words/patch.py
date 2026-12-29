s=open('/tmp/claude-0/s/787916103361/scratchpad/review/words/walk.cpp').read()
a=s.index('typedef array<int,4> K;'); head=s[:a].replace('usage: walk START.txt WANT.txt SECONDS SEED > graphs','usage: walk2 START.txt TARGETS.txt SECONDS SEED > graphs').replace('Aim: every edge class (d,h) of the model occurs in one of the graphs written.','Aim: every pair type of the model (same context, or edge) occurs in one of the graphs written.').replace('WANT: lines  a b c d  for d=(a,b), h=(c,d)','TARGETS: see targets.py')
tail='''typedef array<int,8> K;
template<class Fn> void each(const G&N,Fn fn){for(int i=0;i<30;i++){int a=i/10; for(int t=1;t<3;t++){int b=(a+t)%3,c=3-a-b; int d0=deg(N,i,b),d1=deg(N,i,c);
  for(int j=10*a;j<10*a+10;j++) if(j!=i) fn(K{0,0,d0,d1,deg(N,j,b),deg(N,j,c),pc(N[i]&N[j]&MASK[b]),pc(N[i]&N[j]&MASK[c])});
  for(int j=10*b;j<10*b+10;j++) if(N[i]>>j&1) fn(K{1,1,d0,d1,deg(N,j,a),deg(N,j,c),0,0});}}}
int dist(const G&N,const K&t){int best=99; each(N,[&](const K&k){if(k[0]!=t[0]||k[1]!=t[1]) return; int v=0; for(int x=2;x<8;x++) v+=abs(k[x]-t[x]); if(v<best) best=v;}); return best;}
int main(int n,char**v){rng.seed(atoi(v[4])); for(int i=0;i<30;i++) for(int j=i+1;j<30;j++) if(i/10!=j/10) P.push_back({i,j});
  vector<G> pool; FILE*f=fopen(v[1],"r"); G g; while(true){bool ok=true; for(int i=0;i<30;i++) if(fscanf(f,"%x",&g[i])!=1) ok=false; if(!ok) break; if(good(g)) pool.push_back(g);} fclose(f);
  vector<K> want; f=fopen(v[2],"r"); K k; while(true){bool ok=true; for(int i=0;i<8;i++) if(fscanf(f,"%d",&k[i])!=1) ok=false; if(!ok) break; want.push_back(k);} fclose(f);
  set<K> cov; vector<G> out; auto t0=chrono::steady_clock::now(); double T=atof(v[3]); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}; long steps=0; vector<int> fails(want.size(),0);
  int start=atoi(v[5]); for(int i=0;i<start&&i<(int)pool.size();i++){size_t b=cov.size(); each(pool[i],[&](const K&k){cov.insert(k);}); if(cov.size()>b) out.push_back(pool[i]);}
  while(el()<T){ vector<int> c; int m=1<<30; for(size_t q=0;q<want.size();q++) if(!cov.count(want[q])){if(fails[q]<m){m=fails[q];c.clear();} if(fails[q]==m) c.push_back(q);} if(c.empty()) break; int bi=c[rng()%c.size()]; K t=want[bi]; fails[bi]++;
    G N=pool[rng()%pool.size()]; for(int r=0;r<20;r++){const G&M=pool[rng()%pool.size()]; if(dist(M,t)<dist(N,t)) N=M;} int D=dist(N,t);
    for(int s=0;s<1500*(1+m)&&D>0;s++){ steps++; G M=N; int m=1+rng()%3; for(int e=0;e<m;e++){auto q=P[rng()%P.size()]; int a=q.first,b=q.second; if(M[a]>>b&1){del(M,a,b);} else {u c=M[a]&M[b]; while(c){int l=__builtin_ctz(c); c&=c-1; if(rng()&1) del(M,a,l); else del(M,b,l);} add(M,a,b);}}
      complete(M); if(!good(M)) continue; int E=dist(M,t); if(E<=D||rng()%50==0){N=M;D=E;}}
    if(D==0){each(N,[&](const K&k){cov.insert(k);}); out.push_back(N); pool.push_back(N);} }
  int c=0,c0=0,w0=0; for(auto&q:want){c+=cov.count(q); if(!q[0]){w0++; c0+=cov.count(q);}} fprintf(stderr,"steps %ld graphs %zu types %d of %zu, same context %d of %d, %.0fs\\n",steps,out.size(),c,want.size(),c0,w0,el());
  for(auto&N:out){for(int i=0;i<30;i++) printf("%x ",N[i]); printf("\\n");}}
'''
open('/tmp/claude-0/s/787916103361/scratchpad/review/words/walk2.cpp','w').write(head+tail)
