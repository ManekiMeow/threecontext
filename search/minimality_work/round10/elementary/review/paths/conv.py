"""stored graphs of graphs.txt/graphs2.txt -> out/start.txt (thirty hexadecimal 30-bit masks per line)"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
R='/home/user/threecontext/search/minimality_work/round10/'
with open('out/start.txt','w') as f:
    for n in ('graphs2.txt','graphs.txt'):
        for l in open(R+n):
            r=[tuple(int(x,16) for x in w.split(',')) for w in l.split()]
            if len(r)==30: f.write(' '.join('%x'%(a|b<<10|c<<20) for a,b,c in r)+'\n')
