"""How much the stored certificates depend on the constant 41/20 (information, not part of the proof).
If F <= (41+x)/20 replaces F <= 41/20, the 7x7 block of class d becomes block + x G_d with G_d = 10 [Re <y g|1-psi psi*|z g>] >= 0, tr G_d <= 10 (4 + 3 sums...) , so the weighted sum grows by
x sum_d <W_d, G_d>, W_d = L_d L_d^T. Crude bound: <W_d,G_d> <= lambda_max(W_d) tr G_d and tr G_d <= 70 r_d, sum_d r_d = 1."""
import sys,re,json,gzip; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
M=Model(); R=[r for r in M.rows('G','rootwords.py:matrix:136') if len(r.form)==7]
for case in ('noleaf','leaf'):
    t=open('/home/user/threecontext/search/minimality_work/round10/logs/elementary_%s_verify.log'%case).read(); c,e=map(int,re.search(r'weighted sum <= (-?\d+) \+ (\d+)',t).groups()); gap=-(c+e)/2**44
    F=json.loads(gzip.decompress(open(ELEM+'/cert_%s.json.gz'%case,'rb').read()))['factors']; top=[]
    for r in R:
        if str(r.index) in F: L=np.zeros((7,7)); [L.__setitem__((a,slice(0,a+1)),row) for a,row in enumerate(F[str(r.index)])]; W=L@L.T; top.append((np.linalg.eigvalsh(W)[-1]*70/(1+(r.loc['d']!=r.loc['e'])),np.trace(W)*10/(1+(r.loc['d']!=r.loc['e'])),r.loc['d']))
    m=max(top); print(case,'constant',c/2**44,'gap %.3e'%gap,'largest weight bound %.3e class %s'%(m[0],m[2]),'tolerated x (crude) %.4f'%(gap/m[0]),'i.e. F <= 41/20 + %.1e'%(gap/m[0]/20))
