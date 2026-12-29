"""The two 22x22 integer matrices of the authors' proof for three events (note 35, three_hall.json), checked exactly.  Not needed any more: section 10.4 of REPORT.md proves the statement by hand.
Rows 0,1,2,6 in C, columns 3,4,5 in B; row i<3 sees exactly the two columns different from i+3; vectors psi, then f_i, P f_i, T f_i for i=0,...,6.
Identity: <M,Gram> + sum_i b_i (t_i - sum_j [f_i,f_j]) = L (8[PR,TR] - 5|R|^2) with R = psi - f_0 - f_1 - f_2 - f_6, while 8[PR,TR] <= 5|R|^2 for the sum R of six rows."""
from matrices import Pattern,comb,lin,trace,full,minors
THREE_ONE=full("""942
604 1824
-953 -1561 3122
-550 -646 1257 1292
592 1580 -1339 -638 1822
-1019 -1339 2678 1256 -1607 3214
-550 -645 1256 1283 -639 1257 1278
592 1580 -1339 -638 1819 -1605 -638 1822
-1019 -1339 2678 1256 -1606 3211 1256 -1607 3214
-550 -645 1256 1283 -638 1256 1276 -639 1257 1278
389 20 206 -398 -424 622 -391 -424 622 -391 2808
-1152 -204 -2 0 252 2 0 252 2 0 -4117 8234
-641 -904 0 0 -846 0 0 -846 0 0 -2953 5909 5906
573 -12 367 -465 20 288 -459 63 289 -459 896 -708 39 3050
-1280 -333 30 0 -332 44 0 -417 43 0 -808 1516 0 -4962 9924
-818 -1263 0 0 -1179 0 0 -1265 0 0 -66 0 27 -4141 8240 8282
573 -12 367 -465 63 289 -459 20 288 -459 896 -708 39 987 -841 -20 3050
-1280 -333 30 0 -417 43 0 -332 44 0 -808 1516 0 -841 1682 0 -4962 9924
-818 -1263 0 0 -1265 0 0 -1179 0 0 -66 0 27 -21 0 41 -4141 8240 8282
888 426 -642 -606 580 -799 -606 580 -799 -606 -591 527 248 32 -38 -163 32 -38 -163 2202
-1915 -755 1397 1256 -911 1710 1256 -911 1710 1256 635 71 0 -45 83 0 -45 83 0 -4275 8550
-1801 -726 1256 1332 -723 1256 1329 -723 1256 1329 343 0 0 -179 0 0 -179 0 0 -4211 8393 8422""")                                                                                       # psi, then f_i, P f_i, T f_i for i=0,...,6; row 6 sees column 3 and not 4, 5
THREE_TWO=full("""174
205 362
-287 -522 1044
-120 -208 398 416
205 316 -437 -123 362
-287 -438 875 232 -522 1044
-120 -124 232 247 -208 398 416
196 262 -438 -112 262 -438 -112 344
-282 -425 863 232 -425 863 232 -465 930
-99 -124 232 236 -124 232 236 -87 176 174
-12 1 214 -102 15 211 -105 -73 273 -62 520
-122 -192 -22 0 -217 -22 0 -125 -2 0 -618 1236
-126 -184 0 0 -208 0 0 -171 0 0 -596 1191 1192
-12 15 211 -105 1 214 -102 -73 273 -62 219 -22 1 520
-122 -217 -22 0 -192 -22 0 -125 -2 0 -22 44 0 -618 1236
-126 -208 0 0 -184 0 0 -171 0 0 1 0 -2 -596 1191 1192
5 -78 199 -86 -78 199 -86 10 180 -55 145 73 29 145 73 29 518
-138 -90 63 0 -90 63 0 -265 85 0 36 -109 0 36 -109 0 -670 1340
-126 -134 0 0 -134 0 0 -131 0 0 -50 0 21 -50 0 21 -576 1118 1152
168 65 -163 -99 65 -163 -99 135 -205 -104 -143 90 62 -143 90 62 22 -104 -13 430
-379 -240 403 232 -240 403 232 -277 482 232 209 -1 0 209 -1 0 59 45 0 -797 1594
-323 -164 232 263 -164 232 263 -147 232 251 81 0 0 81 0 0 -9 0 0 -749 1491 1498""")                                                                                       # the same vectors; row 6 sees columns 3 and 4, nothing is assumed about 5
def three(case):
    M,L,b,edges,free=((THREE_ONE,314,(-3480,-3322,-3322),[(6,3)],[]),(THREE_TWO,58,(-596,-596,-612),[(6,3),(6,4)],[(6,5)]))[case]
    six=[(i,j) for i in range(3) for j in range(3,6) if j!=i+3]; p=Pattern({0:'C',1:'C',2:'C',6:'C',3:'B',4:'B',5:'B'},six+edges,free); V=[comb((1,'psi'))]+[comb((1,(a,i))) for i in range(7) for a in 'fPT']
    R=lambda a:comb((1,'psi'),*[(-1,(a,i)) for i in (0,1,2,6)])
    # t_i - sum_j [f_i,f_j] vanishes for the confined rows i=0,1,2; here it is kept as a separate term with the weight b_i
    conf=lin(*[(b[i],lin((1,p.t(i)),*[(-1,p.o(i,j)) for j in (3,4,5)])) for i in range(3)])
    return lin((1,trace(p,M,V)),(1,conf)),lin((8*L,p.ip(R('P'),R('T'))),(-5*L,p.ip(R('f'),R('f')))),[M]
if __name__=='__main__':
    for case in (0,1):
        lhs,goal,(M,)=three(case); m=minors(M); assert not lin((1,lhs),(-1,goal)) and len(m)==22 and min(m)>0; print('row 6 sees columns',('3','3 and 4')[case],': identity exact, 22 leading minors positive, the last is',m[-1])
