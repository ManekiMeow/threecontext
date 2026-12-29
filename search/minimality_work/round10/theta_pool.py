"""Lovasz number of the complement for a list of graphs (3 = three-context paradox)."""
import sys,pickle,time,numpy as np,clarabel; from scipy import sparse
R2=2**.5; pos={}; n=0
for j in range(30):
    for i in range(j+1): pos[i,j]=n; n+=1
def theta(k):
    E=[(i,j) for j in range(30) for i in range(j) if i//10!=j//10 and k[i][j//10]>>(j%10)&1]; m=30+len(E); q=np.zeros(m); q[:30]=-1; q[30:]=-2
    r=[0]*30+[1+pos[i,i] for i in range(30)]+[1+pos[e] for e in E]; c=list(range(30))+list(range(30))+list(range(30,m)); v=[1.]*30+[-1.]*30+[-R2]*len(E); A=sparse.csc_matrix((v,(r,c)),shape=(1+n,m)); b=np.zeros(1+n); b[0]=1
    st=clarabel.DefaultSettings(); st.verbose=False; st.max_threads=1; s=clarabel.DefaultSolver(sparse.csc_matrix((m,m)),q,A,b,[clarabel.ZeroConeT(1),clarabel.PSDTriangleConeT(30)],st).solve(); return -s.obj_val,np.array(s.x[:30]),len(E)
if __name__=='__main__':
    K=[]; 
    for f in sys.argv[2:]: o=pickle.load(open(f,'rb')); K+=o['pool'] if isinstance(o,dict) else o[0]
    K=list(dict.fromkeys(K)); part,parts=map(int,sys.argv[1].split('/')); t=time.time(); out=[]
    for k in K[part::parts]: th,p,e=theta(k); out.append((th,k,e))
    out.sort(key=lambda x:-x[0]); pickle.dump(out,open(f'theta_{part}.pkl','wb')); print(len(out),'graphs %.0fs'%(time.time()-t),[(round(a,4),e) for a,_,e in out[:12]],flush=True)
