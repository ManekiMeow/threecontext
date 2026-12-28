"""number of rows and an example (names and coefficients) for every code line of the part"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *
MINE=[('G','d19.py:apply:52'),('G','d19.py:apply:71'),('I','d19.py:apply:43'),('I','d19.py:apply:48'),('I','d19.py:apply:51'),('I','d19.py:apply:63'),('I','d19.py:apply:70'),('I','d19.py:apply:73'),
('G','variance19.py:apply:49'),('G','variance19.py:apply:57'),('I','variance19.py:apply:32'),('I','variance19.py:apply:48'),
('E','curvature.py:apply:69'),('G','curvature.py:apply:47'),('G','curvature.py:apply:62'),('I','curvature.py:apply:46'),('I','curvature.py:apply:49'),('I','curvature.py:apply:71'),
('G','pair_charge.py:add:18'),('G','pair_charge.py:grouped:50'),('I','pair_charge.py:profile:26')]
if __name__=='__main__':
    M=Model(); L=M.lines()
    for k,l in MINE:
        R=M.rows(k,l); print(k,l,L[k,l],len(R),'first index',R[0].index,'loc keys',sorted(R[0].loc),'d' in R[0].loc and sorted({r.loc['d'] for r in R})[:3])
    print(sorted(L))
