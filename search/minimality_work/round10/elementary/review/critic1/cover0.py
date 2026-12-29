"""Which stored lines belong to the three parts, are all used lines covered, how many rows; which rows are empty (all coefficients zero)."""
import sys,json; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model(); L=M.lines()
P=dict(base='''E model.py:exchange:107
E model.py:exchange:109
E model.py:exchange:116
E model.py:link:191
E model.py:profile:159
G model.py:profile:160
I model.py:exchange:91
I model.py:exchange:93
I model.py:exchange:96
I model.py:profile:130
I model.py:profile:131
I model.py:profile:132
I model.py:profile:141
I model.py:profile:156
E projections.py:grouped:171
E projections.py:grouped:173
E projections.py:identify:104
E projections.py:sum_projections:188
E projections.py:through_cell:265
E projections.py:through_cell:267
G projections.py:edge_energies:274
G projections.py:grouped:177
I projections.py:edge_energies:275
I projections.py:pair_block:112
G twice_split:arrow:29''',energies='''G d19.py:apply:52
G d19.py:apply:71
I d19.py:apply:43
I d19.py:apply:48
I d19.py:apply:51
I d19.py:apply:63
I d19.py:apply:70
I d19.py:apply:73
G variance19.py:apply:49
G variance19.py:apply:57
I variance19.py:apply:32
I variance19.py:apply:48
E curvature.py:apply:69
G curvature.py:apply:47
G curvature.py:apply:62
I curvature.py:apply:46
I curvature.py:apply:49
I curvature.py:apply:71
G pair_charge.py:add:18
G pair_charge.py:grouped:50
I pair_charge.py:profile:26''',angles='''E coupled.py:apply:115
E coupled.py:apply:117
E coupled.py:apply:133
E coupled.py:apply:135
G coupled.py:apply:57
G coupled.py:apply:108
G coupled.py:apply:143
G coupled.py:apply:145
I coupled.py:apply:65
I coupled.py:apply:96
I coupled.py:apply:110
I coupled.py:apply:112
I coupled.py:apply:114
I coupled.py:Q:159
E pencil.py:apply:102
G pencil.py:apply:90
G pencil.py:apply:91
G pencil.py:apply:94
I fastcancel.py:apply:55
E adjacent_mass.py:apply:38
G adjacent_mass.py:apply:61
I adjacent_mass.py:apply:62
I adjacent_mass.py:apply:72
I adjacent_mass.py:apply:76
I adjacent_mass.py:apply:78''')
if __name__=='__main__':
    U=json.load(open('/home/user/threecontext/search/minimality_work/round10/elementary/review/used_lines.json')); kind=dict(equalities='E',nonnegative='I',factors='G'); used={(kind[a[0]],a[1]):b for a,b in U}
    mods=('model.py','projections.py','twice_split','d19.py','variance19.py','curvature.py','pair_charge.py','coupled.py','pencil.py','fastcancel.py','adjacent_mass.py')
    mine={tuple(x.split(' ',1)):k for k,v in P.items() for x in v.split('\n')}
    print('lines in my three parts',Counter(mine.values()),len(mine))
    print('used lines of these modules that no report covers:',[k for k in used if k[1].split(':')[0] in mods and k not in mine])
    print('covered lines that are not used:',[k for k in mine if k not in used])
    print('stored lines of these modules outside the parts:',[(k,n) for k,n in L.items() if k[1].split(':')[0] in mods and k not in mine])
    for k,part in mine.items():
        R=M.rows(*k); z=sum(1 for r in R if not (r.form if r.kind!='G' else any(e for w in r.form for e in w))); sz=Counter(len(r.form) for r in R) if k[0]=='G' else ''
        print(part,k,'rows',len(R),'stored',L[k],'empty',z,'used',used.get(k),dict(sz) if sz else '')
