from own import *
import glob
ALL=set(); [ALL.update(classes_of(a)) for a in COV]; print('classes in cov',len(ALL)); M=Model(); D={tuple(r.loc['d']) for r in M.rows('I','d19.py:apply:63')}; print('model classes',len(D),'missing in cov',sorted(D-ALL))
def walk(o,out):
    if isinstance(o,np.ndarray) and o.shape==(30,30): out.append(np.array(o,bool))
    elif isinstance(o,np.ndarray) and o.ndim==3 and o.shape[1:]==(30,30): out+= [np.array(a,bool) for a in o]
    elif isinstance(o,dict): [walk(v,out) for v in o.values()]
    elif isinstance(o,(list,tuple)): [walk(v,out) for v in o]
for f in glob.glob('/tmp/claude-0/s/787916103361/scratchpad/review/*/*.pkl')+glob.glob('/tmp/claude-0/s/787916103361/scratchpad/review/*/*.npz'):
    if os.path.getsize(f)>3e6 or 'critic' in f: continue
    try:
        o=pickle.load(open(f,'rb')) if f.endswith('.pkl') else {k:np.load(f,allow_pickle=True)[k] for k in np.load(f,allow_pickle=True).files}
    except Exception as e: continue
    out=[]; 
    try: walk(o,out)
    except RecursionError: continue
    hit=[k for k,a in enumerate(out) if {(1,2),(2,1)}&set(classes_of(a))]
    if out: print(f[f.index('review/')+7:],len(out),'graphs with (1,2) or (2,1):',hit[:6],'allowed',[allowed(out[k]) for k in hit[:3]])
