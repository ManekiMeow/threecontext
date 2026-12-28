import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model()
MY=[('E','coupled.py:apply:115'),('E','coupled.py:apply:117'),('E','coupled.py:apply:132'),('E','coupled.py:apply:133'),('E','coupled.py:apply:135'),('G','coupled.py:apply:57'),('G','coupled.py:apply:108'),('G','coupled.py:apply:143'),('G','coupled.py:apply:145'),
('I','coupled.py:apply:65'),('I','coupled.py:apply:96'),('I','coupled.py:apply:110'),('I','coupled.py:apply:112'),('I','coupled.py:apply:114'),('I','coupled.py:Q:159'),
('E','pencil.py:apply:102'),('G','pencil.py:apply:90'),('G','pencil.py:apply:91'),('G','pencil.py:apply:94'),('I','fastcancel.py:apply:55'),
('E','adjacent_mass.py:apply:38'),('G','adjacent_mass.py:apply:61'),('I','adjacent_mass.py:apply:62'),('I','adjacent_mass.py:apply:72'),('I','adjacent_mass.py:apply:76'),('I','adjacent_mass.py:apply:78')]
for k,l in MY:
    R=M.rows(k,l)
    print('=====',k,l,len(R))
    r=R[0]
    print('loc',r.loc)
    if k=='G':
        print('size',Counter(len(q.form) for q in R))
        for i in range(len(r.form)):
            for j in range(i+1): print(i,j,M.names(r.form[i][j]) if len(r.form[i][j])<8 else ('...%d terms'%len(r.form[i][j]),list(M.names(r.form[i][j]).items())[:4]))
    else:
        print('len',Counter(len(q.form) for q in R).most_common(5))
        print(list(M.names(r.form).items())[:12])
