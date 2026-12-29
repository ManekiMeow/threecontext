"""Run the authors' exact control programs on the realization in case.json (generic, not derived from the H33 weights).
Only integrality lines are changed (exact fractions are kept) and psd tests of blocks are done in floating point (relative tolerance 1e-9);
linear equations and scalar inequalities are evaluated exactly.  One forked child per program."""
import sys,os,json,time,signal,traceback,importlib.abc,importlib.util
from fractions import Fraction
import numpy as np
R='../../../unequal'; sys.dont_write_bytecode=True
sys.path[:0]=[R,R+'/../degree30']
J=json.load(open('./'+os.environ.get('CASE','case.json'))); n=sum(J['sizes']); CASE=(tuple(J['sizes']),[r[:n] for r in J['gram'][:n]])
RULES={
'control_incidence':[("        z, r = divmod(x * c.numerator, c.denominator)\n        assert not r\n        return z\n","        return x * Fraction(c)\n"),
                     ("            assert q.denominator == 1, (key, q)\n            values[idx] = int(q)\n","            values[idx] = q\n")],
'control_spectral':[("        assert value.denominator == 1, (name, value)\n        values[idx] = int(value)\n","        values[idx] = value\n")],
'control_quotient':[("            assert q.denominator == 1\n            values[i] = int(q)\n","            values[i] = q\n")],
'control_joint':[("                        assert values[0] * 50 * g[i][i] ** 2 % denominator**2 == 0\n                        terms += values[0] * 50 * g[i][i] ** 2 // denominator**2\n","                        terms += Fraction(values[0] * 50 * g[i][i] ** 2, denominator**2)\n"),
                 ("                    assert values[0] * num % den == 0\n                    terms += values[0] * num // den\n","                    terms += Fraction(values[0] * num, den)\n"),
                 ("        assert terms % n == 0\n        values[idx] = terms // n\n","        values[idx] = Fraction(terms, n)\n")],
'control_rectangle_cov':[("            assert values[0] * raw % (den * o[0]) == 0\n            values[idx] = values[0] * raw // (den * o[0])\n","            values[idx] = Fraction(values[0] * raw, den * o[0])\n")],
'control_rectangles':[("            assert 0 <= num <= 10 * values[0] * div and num % div == 0\n            values[idx] = num // div\n","            assert 0 <= num <= 10 * values[0] * div\n            values[idx] = Fraction(num, div)\n")],
}
def patched(name):
    s=open(f'{R}/{name}.py').read()
    for a,b in RULES.get(name,()): assert s.count(a)==1,(name,a[:60]); s=s.replace(a,b)
    if name in RULES:
        k=s.index('\nfrom ') if '\nfrom ' in s else s.index('\nimport '); s=s[:k]+'\nfrom fractions import Fraction'+s[k:]
    return s
class Hook(importlib.abc.MetaPathFinder,importlib.abc.Loader):
    def find_spec(self,name,path,target=None): return importlib.util.spec_from_loader(name,self,origin=f'{R}/{name}.py') if name in RULES else None
    def create_module(self,spec): return None
    def exec_module(self,m): m.__file__=f'{R}/{m.__name__}.py'; exec(compile(patched(m.__name__),m.__file__,'exec'),m.__dict__)
sys.meta_path.insert(0,Hook())
class Done(BaseException): pass
class TO(BaseException): pass
import control,audit_h33
def first(): return CASE
def stop(*a): raise Done()
low=[0.0]
def fpsd(M):
    k=len(M); assert all(len(r)==k for r in M) and all(M[i][j]==M[j][i] for i in range(k) for j in range(i))
    mx=max([abs(M[i][i]) for i in range(k)]+[0]);
    if not mx: assert not any(any(r) for r in M); return 0
    A=np.array([[float(Fraction(x,mx)) for x in r] for r in M]); w=np.linalg.eigvalsh(A); low[0]=min(low[0],w[0]); assert w[0]>-1e-9,('psd',k,float(w[0])); return int((w>1e-9).sum())
for m in (control,audit_h33): m.h33=first; m.refined_h33=stop
control.asymmetric_h33=stop; control.psd_rank=fpsd
import control_joint; control_joint.psd_rank=fpsd
import control_full
t0=time.time(); T=float(sys.argv[1]); lim=int(sys.argv[2]); inst=control_full.instance(*CASE); print('instance',round(time.time()-t0),'s, variables',len(inst[1].ids),'digits of the unit',len(str(inst[2][0])),flush=True)
used=[False]; old=control_full.instance
def instance(sizes,gram):
    if (sizes,gram)==CASE and not used[0]: used[0]=True; return inst
    return old(sizes,gram)
control_full.instance=instance
def al(*a): raise TO()
for name in sys.argv[3:]:
    left=T-(time.time()-t0)
    if left<4: print(name+': not started'); continue
    t=time.time(); pid=os.fork()
    if pid: os.waitpid(pid,0); continue
    signal.signal(signal.SIGALRM,al); signal.alarm(int(min(lim,left-1))); out=os.dup(1); tmp=os.open(f'c_{name}.out',os.O_CREAT|os.O_TRUNC|os.O_RDWR); os.dup2(tmp,1)
    try: exec(compile(patched(name),f'{R}/{name}.py','exec'),{'__name__':'__main__','__file__':f'{R}/{name}.py'}); res='finished'
    except Done: res='PASS'
    except TO: res='time limit'
    except BaseException as e: res='FAIL '+type(e).__name__+' '+str(e)[:200]+' | '+' < '.join(f'{f.filename.split("/")[-1]}:{f.lineno}' for f in traceback.extract_tb(e.__traceback__)[-4:])
    signal.alarm(0); sys.stdout.flush(); txt=open(f'c_{name}.out').read().strip().replace('\n',' / ')
    os.write(out,f'{name}: {res} {time.time()-t:.0f}s low {low[0]:.1e} | {txt[-170:]}\n'.encode()); os._exit(0)
