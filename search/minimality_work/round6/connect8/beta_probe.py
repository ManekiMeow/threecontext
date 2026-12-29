"""GUIDANCE: min over admissible real events of beta^2/kappa^2 (certificate p = (0,p2,0): > 1 for every event is a contradiction)."""
import sys
sys.argv=[sys.argv[0],'7','0','0']
exec(open('/home/user/threecontext/search/minimality_work/round6/connect8/lp_probe.py').read().split("t0=time.time()")[0])
import time
t0=time.time()
for nu in (0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.6):
    out=[]
    for n in (2,3,4,5,6,7):
        b=oracle(np.array([0.,1.,0.]),nu,1-nu,n,12)
        out.append("n%d %.3f"%(n,b[0]))
        if n==4: b4=b
        if n==3: b3=b
    print("nu %.2f  min beta^2/kappa^2 (kappa^2=1-nu): "%nu,"  ".join(out)," n4 at",b4[3],b4[4],b4[5],"| n3 at",b3[3],b3[4],b3[5],flush=True)
    if time.time()-t0>50: break
