"""GUIDANCE: is B_z^2 >= 12 c_z - 1, i.e. alpha^2/nu + 2 beta^2/kappa^2 + 4 alpha beta >= 3, for every admissible real event?"""
import sys
fr_list=[float(x) for x in sys.argv[1].split(",")]
sys.argv=[sys.argv[0],'9','0','0']
exec(open('/home/user/threecontext/search/minimality_work/round6/connect8/lp_probe.py').read().split("t0=time.time()")[0])
import time
t0=time.time()
for fr in fr_list:
  for nu in (0.1,0.2,0.25,0.3,0.4,0.5,0.6):
    out=[]; w=(9,)
    for n in (3,4,5,6):
        b=oracle(np.array([1.,2.,4.]),nu,fr*(1-nu),n,12)
        out.append("n%d %.4f"%(n,b[0]))
        if b[0]<w[0]: w=b
    print("fr %.2f nu %.2f min of form (need >=3): "%(fr,nu),"  ".join(out)," worst n=%s x=%s f=%s c=%s"%(w[2],w[3],w[4],w[5]),flush=True)
    if time.time()-t0>70: sys.exit()
