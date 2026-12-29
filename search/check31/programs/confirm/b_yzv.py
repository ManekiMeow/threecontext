"""second arithmetic program of the authors (audit_five.py) on joint_five_YZ_variance.json.gz: only the file name is redirected"""
import sys,gzip,runpy,builtins,io,pathlib
R='../../../unequal'; sys.path.insert(0,R); sys.dont_write_bytecode=True
go=gzip.open; hits=[]
def new(f,*a,**k):
    s=str(f)
    if s.endswith('joint_five_YZ.json.gz'): s=s.replace('joint_five_YZ.json.gz','joint_five_YZ_variance.json.gz'); hits.append(s); return go(s,*a,**k)
    return go(f,*a,**k)
gzip.open=new
rb=pathlib.Path.read_bytes
def rbn(self):
    if self.name=='joint_five_YZ.json.gz': self=self.with_name('joint_five_YZ_variance.json.gz'); hits.append(str(self))
    return rb(self)
pathlib.Path.read_bytes=rbn
sys.argv=['audit_five.py','YZ']+'--localize --cycles --triples --paths --frames --conditional --variance --compare'.split()
try: runpy.run_path(R+'/audit_five.py',run_name='__main__')
finally: print('files redirected:',hits)
