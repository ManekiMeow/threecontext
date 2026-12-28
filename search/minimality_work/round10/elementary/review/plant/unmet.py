import sys; sys.argv=['x','none','0','0','0','ok1.txt']; src=open('cover_eval.py').read().split('need=set()')[0]; exec(src); import json,gzip
R=ELEM+'/'; D=[pickle.load(open(f'ce_{p}.pkl','rb')) for p in (0,1)]; tags=D[0][0]; met=D[0][1]|D[1][1]; pos={t[1]:k for k,t in enumerate(tags)}; seen=set().union(*A.values())
for f in __import__('glob').glob('../cov_*.pkl'): seen|=pickle.load(open(f,'rb'))[0]
need=set()
for case in ('noleaf','leaf'):
    c=json.loads(gzip.decompress(open(R+f'cert_{case}.json.gz','rb').read())); u={int(i) for i in c['equalities']}; un={i for i in u if not met[pos[i]]}; T=Counter(); other=0
    for l in {tags[pos[i]][0] for i in un}:
        for r in M.rows('E',l):
            if r.index in un:
                q={k[0] for k in M.names(r.form) if isinstance(k,tuple) and isinstance(k[0],tuple) and k[0] in NUM}; w={NUM[a] for a in q}
                if not w: other+=1; continue
                T[tuple(sorted(w))]+=1; need|={a for a in w if a not in seen}
    print(case,'unmet used equations',len(un),'types involved',len(set().union(*map(set,T))),'of these reached by a test graph',len({a for t in T for a in t if a in seen}),'without a type name',other)
inv={}
for q,r in NUM.items(): inv.setdefault(r,q)
for r in sorted(need)[:60:6]: print(r,inv[r])
print(len(need))
got=set()
for f in ('rfound0.txt','rfound1.txt'):
    for l in open(f):
        w=l.split()
        if len(w)==31: got|=fast([int(v,16) for v in w[1:]])
print('needed types still open after the second search',len(need-got)); L=sorted(need-got); open('need.txt','w').writelines(' '.join(map(str,[r,inv[r][0][1],int(bool(inv[r][1])),*[x for z in inv[r][2] for x in z]]))+'\n' for r in L)
