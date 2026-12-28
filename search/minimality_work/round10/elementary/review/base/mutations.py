"""Does the numerical comparison notice errors?  In every line of the part one coefficient of one row (not trivially zero for the configuration) is changed by one unit,
then the comparison of check_num.py is run: every line must report a failure.   usage: mutations.py SEED"""
import copy,random; from check_num import *
rng=random.Random(int(sys.argv[1])); cfg=config(100,a=pickle.load(open('g_any.pkl','rb'))[104]); x=M.x(cfg,moments=True); real=M.rows; store={}; changed={}
def rows(kind,line):
    if (kind,line) not in store:
        R=real(kind,line); store[kind,line]=R; c=[k for k,r in enumerate(R) if M.scale(r,x)>1e-6]
        while True:
            k=rng.choice(c); r=R[k]
            if kind=='G':
                n=len(r.form); a=rng.randrange(n); b=rng.randrange(a+1); f=r.form[a][b]; cand=[i for i in f if abs(x[i])>1e-6]
                if not cand: continue
                i=rng.choice(cand); form=copy.deepcopy(r.form); form[a][b][i]+=1
                if a!=b: form[b][a][i]=form[a][b][i]
            else:
                cand=[i for i in r.form if abs(x[i])>1e-6]
                if not cand: continue
                i=rng.choice(cand); form=dict(r.form); form[i]+=1
            break
        changed[kind,line]=(k,i); R[k]=r._replace(form=form)
    return store[kind,line]
# the labels of columns and the kind of a triple row are found from the unchanged rows, as in the real run
for k,r in enumerate(real('G','projections.py:grouped:177')): labels177(k,r)
for r in real('E','projections.py:through_cell:267'): component(r)
twice_num(dict(one={}),np.zeros(len(x))); T2=TAB['G','twice_split:arrow:29']; M.rows=rows; new=rows('G','twice_split:arrow:29'); TAB['G','twice_split:arrow:29']=[((k,new[k]),d,X,lab) for (k,r),d,X,lab in T2]
compare_all(cfg); ok=0
for l in sorted(changed):
    f={k for k,_,_ in STAT[l]['fail']} if l in STAT else set(); hit=changed[l][0] in f; ok+=hit; print('%-40s changed row %6d  reported %s'%(l[0]+' '+l[1],changed[l][0],hit))
print('lines',len(changed),'errors found',ok)
