import numpy as np,pickle,time,sys; from scipy import sparse
import os; S=os.environ.get('H33_WORK','.')+'/'
class Mod: pass
def tri_idx(k): iu=np.tril_indices(k); return iu   # entry (i,j) with i<=j listed column by column = (row iu[1], col iu[0])
def load(tag,it=None):
    m=Mod(); a=np.load(S+f'cert/{tag}_arr.npz'); m.ids=pickle.load(open(S+f'cert/{tag}_ids.pkl','rb')); m.pairs=pickle.load(open(S+f'cert/{tag}_pairs.pkl','rb')); m.n=len(m.ids)
    def mat(p,j,v): return sparse.csr_matrix((v,j,p),shape=(len(p)-1,m.n))
    m.E=mat(a['eq_p'],a['eq_j'],a['eq_v']); m.P=mat(a['pos_p'],a['pos_j'],a['pos_v']); m.B=mat(a['blk_p'],a['blk_j'],a['blk_v']); m.sizes=a['sizes']; m.pat=a['pat']
    def sc(A): return np.maximum(1,abs(A).max(axis=1).toarray().ravel())
    m.se,m.sp,w=sc(m.E),sc(m.P),sc(m.B); m.off=np.concatenate([[0],np.cumsum(m.sizes*(m.sizes+1)//2)]); m.blk=np.repeat(np.arange(len(m.sizes)),m.sizes*(m.sizes+1)//2)
    m.div=np.maximum(1,((np.maximum.reduceat(w,m.off[:-1])/32)**.5).astype(int)).astype(float); m.d2=m.div[m.blk]**2; m.diag=np.zeros(m.off[-1],bool); m.idx=[]
    for k in np.unique(m.sizes):
        bs=np.where(m.sizes==k)[0]; idx=m.off[bs][:,None]+np.arange(k*(k+1)//2)[None]; m.idx.append((int(k),bs,idx,np.tril_indices(k))); m.diag[idx[:,np.cumsum(np.arange(1,k+1))-1]]=True
    m.tw=np.where(m.diag,1.,2.); m.wB=w
    if it is not None:
        f=np.load(it); z=f['z']; m.keep=f['keep']; ne,npos=len(m.keep),m.P.shape[0]; m.x=f['x']; m.ye=np.zeros(m.E.shape[0]); m.ye[m.keep]=-z[1:1+ne]/abs(z[0])/m.se[m.keep]; m.yp=z[1+ne:1+ne+npos]/abs(z[0])/m.sp; m.yb=z[1+ne+npos:]/abs(z[0])/np.where(m.diag,1.,2**.5); assert len(m.yb)==m.off[-1]; m.z0=z[0]
    prices(m); return m
def full(v,k,idx,iu): T=np.zeros((len(idx),k,k)); T[:,iu[0],iu[1]]=v[idx]; T[:,iu[1],iu[0]]=v[idx]; return T
def comb(m,ye,yp,yb):
    """residual vector: sum ye*eq + yp*pos + <Y,B>/d2, Y given in the solver's block units"""
    return m.E.T@ye+m.P.T@yp+m.B.T@(yb*m.tw/m.d2)
def prices(m):
    """the grouping of verify_rank_two.error_cost"""
    mult={}; dest={}
    for k,(r,_,_) in m.pairs.items():
        if r: q=next(iter(r)); assert len(r)==1 and r[q]==1; mult[q]=mult.get(q,0)+1; dest[q]=k[0][1]
    b=np.ones(m.n); cls=np.full(m.n,-1); gid=np.full(m.n,-1); G={}
    for k,i in m.ids.items():
        if i==0: continue
        if k[:2] in (('four','norm'),('four','product')): g=k[:2]+(k[2][0],)+k[3:]
        elif k[:2] in (('d19','square'),('d19','half_product'),('four','edge4'),('four','edge2'),('four','marked_energy')): g=k[:2]
        elif k[:2]==('four','countmat'): g=k[:4]
        elif k[:2]==('four','swap'): g=k[:3]+k[-1:]
        elif k[0] in ('d19','four','budget'): continue
        elif k[0] in ('twice','moment'): b[i]=10.; continue
        else:
            q=next(iter(m.pairs[(0,1),((0,1),),k[1]][0] if k[0]=='energy' else m.pairs[k[0]][0])); cls[i]=q; b[i]=(2. if k[0]=='energy' else 1. if k[1]=='r' else 10.)/mult[q]; continue
        gid[i]=G.setdefault(g,len(G))
    b[0]=0; m.b,m.cls,m.gid,m.G=b,cls,gid,G; m.ordn=(cls<0)&(gid<0); m.ordn[0]=False; m.dest=np.zeros(m.n,int)
    for q,d in dest.items(): m.dest[q]=d
    # variables with an own row x>=0 or an own diagonal entry
    m.mask=np.zeros(m.n,bool)
    for A,sel in ((m.P,None),(m.B,m.diag)):
        n=np.diff(A.indptr); r=np.flatnonzero((n==1)&(True if sel is None else sel)); j=A.indices[A.indptr[r]]; v=A.data[A.indptr[r]]; m.mask[j[(v>0)]]=True
    m.mask[0]=False
def price(m,r,sign=True):
    a=np.abs(r)*m.b
    if sign: a=np.where(m.mask&(r<0),0,a)
    e=a[m.ordn].sum(); g=m.gid>=0; M=np.zeros(len(m.G)); np.maximum.at(M,m.gid[g],a[g]); e+=M.sum(); C=np.bincount(m.cls[m.cls>=0],weights=a[m.cls>=0],minlength=m.n)
    return e+C[m.dest==0].max()+C[m.dest==1].max(),a,C,M
def clip(m,yb):
    out=yb.copy(); low=np.zeros(len(m.sizes))
    for k,bs,idx,iu in m.idx:
        ew,V=np.linalg.eigh(full(yb,k,idx,iu)); low[bs]=np.minimum(0,ew).sum(1); Y=(V*np.maximum(0,ew)[:,None,:])@V.transpose(0,2,1); out[idx]=Y[:,iu[0],iu[1]]
    return out,low
