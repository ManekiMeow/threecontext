"""sign defect of the two tens at a stored point. usage: gap.py RULE POINT.npz (degrees 3 to 5)"""
import sys; from strong import *; import joint_screen,joint_catalog,numpy as np
f=eval('lambda k,d:'+sys.argv[1]); old=joint_screen.screened
joint_screen.screened=lambda a,b:joint_catalog.prune({r for r in old(a,b) if all(f(o[0],d[::-1] if o[0]==10 and o[1]==11 else d) for o,d in joint_catalog.marks(r))})
s=model(3,5); x=np.load(sys.argv[2])['x']; n=len(s.pos); joint_limits.apply(s,sign_gap=True); val=lambda F:float(sum(w*x[i] for i,w in F.items() if i<len(x)))
T=dict(names=['sign defect minus 192','row2','row3','row4']); print(sys.argv[2],'new rows',len(s.pos)-n,[round(val(r),4) for r in s.pos[n:n+4]],'sign defect',round(val(joint_limits.defect(s)),2))
