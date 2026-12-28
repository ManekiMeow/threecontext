"""curvature.py:49.  Exact check of the identity printed in REPORT.md:
  (9/70304) (|Y1|^2+|Y2|^2) = c0 - 90(p_i+p_j) + 540 Re<P_B f_i|P_C f_j>,   c0 = (9/70304) alpha^2 < 16,
  Y1 = alpha psi + 712(f_i+f_j) - 1547(P_B f_i+P_C f_j) - 1157(P_C f_i+P_B f_j),   Y2 = 445(f_i-f_j) - 533(P_B f_i-P_C f_j) - 1157(P_C f_i-P_B f_j),   alpha=1408009/3984.
Every inner product is replaced by its independent value: for i != j in one context
  <psi|f>=<psi|P f>=|f|^2=p,  <f|P f>=|P f|^2,  <f_i|f_j>=0,  <P_B f_i|P_C f_i>=0 (no triangle),  <f_i|P f_j>=<P f_i|f_j>=<P f_i|P f_j>."""
from fractions import Fraction as Q; from collections import Counter
al=Q(1408009,3984); w=Q(9,70304)
Y1=dict(psi=al,fi=712,fj=712,Bi=-1547,Cj=-1547,Ci=-1157,Bj=-1157); Y2=dict(fi=445,fj=-445,Bi=-533,Cj=533,Ci=-1157,Bj=1157)
def value(a,b):
    """name of Re<a|b>, None if zero"""
    a,b=sorted((a,b),key=['psi','fi','fj','Bi','Bj','Ci','Cj'].index)
    if a=='psi': return '1' if b=='psi' else 'p'+b[1]
    x,i=a; y,j=b
    if x=='f' and y=='f': return 'p'+i if i==j else None
    if x=='f': return y+i+i if i==j else y+'ij'
    if x==y: return x+i+i if i==j else x+'ij'
    return None if i==j else 'path'+x+i+y+j
s=Counter()
for Y in (Y1,Y2):
    for a,x in Y.items():
        for b,y in Y.items():
            v=value(a,b)
            if v: s[v]+=w*x*y
s={k:v for k,v in s.items() if v}; print(s); assert s=={'1':w*al*al,'pi':-90,'pj':-90,'pathBiCj':540}; print('c0 = %.8f < 16'%float(w*al*al), w*al*al<16, w*al*al)
