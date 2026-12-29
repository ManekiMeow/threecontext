from t_base import *
import t_base
M=Model(); R=Report()
for n in (3,1):
    t_base.run3(n,M,R,cfg=cfg_of(COV[n],77+n))
R.show()
