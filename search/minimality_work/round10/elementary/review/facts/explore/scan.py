from greedy2 import *
for case in (0,1):
    B=blocks(case)
    for which in ((),('cap','one','A7')):
        print('case',case,which,[(round(a,2),round(measure2(case,B,which,[a]),3)) for a in np.linspace(1.3,2.1,17)],flush=True)
    print('two values',[(a,b,round(measure2(case,B,(),[a,b]),3)) for a,b in ((1.5,1.6),(1.5,1.7),(1.4,1.6),(1.6,1.7),(1.55,1.65))],flush=True)
