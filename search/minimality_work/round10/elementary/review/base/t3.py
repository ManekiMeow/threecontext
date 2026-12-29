from check_num import *
S=summary(['n_test.pkl','n_st2.pkl','n_rand.pkl'])
for l in (('G','projections.py:grouped:177'),('G','twice_split:arrow:29'),('E','projections.py:grouped:173')):
    R=M.rows(*l); print(l,sorted({r.loc['d'] for k,r in enumerate(R) if k not in S[l]['tested']}))
