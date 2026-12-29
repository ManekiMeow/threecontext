"""Build the author's model for one case and keep every appended row with file, line and function.

The log survives the deduplications: it holds the forms as they were appended.
"""
import sys, os
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../../unequal')
sys.path[:0]=[R, R+'/../degree30']
import unequal
from unequal import Bank

LOG=[]   # (kind, file, line, function, object)
SKIP={'gram','arrow','var','matrix'}

def origin():
    f=sys._getframe(2)
    while f.f_code.co_name in SKIP or f.f_code.co_name.startswith('<'):
        f=f.f_back
    return os.path.basename(f.f_code.co_filename), f.f_lineno, f.f_code.co_name

class Rec(list):
    kind='?'
    def append(self,x):
        LOG.append((self.kind,*origin(),x)); list.append(self,x)
    def extend(self,xs):
        xs=list(xs); o=origin()
        for x in xs: LOG.append((self.kind,*o,x))
        list.extend(self,xs)

def wrap(s):
    for k,n in (('eq','E'),('pos','P'),('blocks','G')):
        l=getattr(s,k)
        if not isinstance(l,Rec):
            r=Rec(l); r.kind=n; setattr(s,k,r)

_init=Bank.__init__
def init(self,shape):
    _init(self,shape)
    wrap(self)
Bank.__init__=init
_dedup=Bank.dedup
def dedup(self):
    _dedup(self); wrap(self)
Bank.dedup=dedup
