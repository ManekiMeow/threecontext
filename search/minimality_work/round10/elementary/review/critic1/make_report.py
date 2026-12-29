import sys; from cover0 import *
M=Model(); C=M.lines(); L=[l.rstrip('\n').split('|',3) for l in open('lines.txt') if l.strip()]; out=[]; tot=0
for part,title in (('base','base'),('angles','angles'),('energies','energies')):
    Q=[x for x in L if x[0]==part]; n=sum(C[tuple(x[1].split(' ',1))] for x in Q); tot+=n; out.append('### %s: %d lines, %s rows\n'%(title,len(Q),format(n,','))); out+=['- **%s** (%s). %s: %s'%(x[1],format(C[tuple(x[1].split(' ',1))],','),x[2],x[3]) for x in Q]; out.append('')
T=open('report_text.md').read(); assert '@@LINES@@' in T and '@@TOTAL@@' in T; open('REPORT.md','w').write(T.replace('@@LINES@@','\n'.join(out)).replace('@@TOTAL@@',format(tot,','))); print(len(L),'lines',tot,'rows')
