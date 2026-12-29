"""Rule out one path and two disjoint pairs among degree-two neighbourhoods."""
import gzip
import json
from pathlib import Path
from model import total
from verify import residual
from verify_five_low import equations
from verify_four_antichain import Four, ZERO, row, col, D

# Each test is a sequence of (path-mask, minimum multiplicity).
# Zero omits that mask, a negative number sets the maximum to its modulus.
TESTS = {
    "noP": ((5,0),),
    "noC_QP+2": ((2,0),(5,2)),
    "noC_QE+1": ((2,0),(1,1)),
    "noE_QC+1_QP-1": ((1,0),(2,1),(5,-1)),
    "ends": ((1,1),(2,1),(5,1)),
    "both": ((1,0),(2,1),(5,2)),
}


class Profile(Four):
    def __init__(self,test):
        self.test = TESTS[test]
        self.split = test in ("both","ends")
        super().__init__("211")

    def masks(self):
        for mask in super().masks():
            if any(mask & c == c for c in self.support):
                continue
            if any((mask & 7) == b and not n for b,n in self.test):
                continue
            if self.split:
                for h in range(max(0,3-mask.bit_count()),4):
                    yield mask,h
            else:
                yield mask

    def occurrence(self):
        for b,n in self.test:
            if n:
                weights = []
                for key,g in self.g.items():
                    mask = key[0] if self.split else key
                    w = (6 if n>0 else -6)*int((mask & 7) == b)-n
                    weights.append((w,g))
                self.weighted(weights)

    def local(self,key):
        if not self.split:
            return super().local(key)
        mask,h = key
        names,eqs,bounds,_ = equations(self.code,mask,h)
        def entry(tag):
            return self.var("g",key,tag) if tag is not None else ZERO

        g = [[entry(tag) for tag in line] for line in names]
        state = g[0][0]
        u = total(g[0][col(j)] for j in self.U)
        self.pos.append(9*u - 6*state)
        self.pos.extend(14*state - 135*g[0][row(i)] for i in D)
        if 0 < h < 3:
            self.projections(h,g,entry,state-u)
        self.blocks.append(g)
        self.eq.extend(total(v*entry(k) for k,v in eq.items()) for eq in eqs)
        self.pos.extend(total(-v*entry(k) for k,v in b.items()) for b in bounds)
        self.pos.append(14*u - 6*state -
                        8*total(g[col(j)+1][col(k)+2] for j in self.U for k in self.U if j!=k))
        return g

    def projections(self,h,g,entry,unlisted):
        # z is the sum on the h unlisted contacts, already at the last
        # index. Append Pz, Tz by orthogonal projection onto A and C.
        z = len(g)-1
        mass = g[0][z]
        left = unlisted-mass
        self.pos.extend([(3-h)*g[0][0]-9*left,9*left-(2-h)*g[0][0]])
        p,t = [mass],[mass]
        for i in range(12):
            a = row(i)
            p.extend([g[z][a+1],g[z][a+1],entry(("PzT",i))])
            if i < 5:
                t.extend([g[z][a],entry(("TzP",i)),entry(("TzT",i))])
            else:
                t.extend([g[z][a+2],entry(("TzP",i)),g[z][a+2]])
        P,T = entry("Pz"),entry("Tz")
        cross = ZERO if h==1 else entry("PTz")
        p.extend([P,P,cross])
        t.extend([T,cross,T])
        for a,b in enumerate(g):
            b.extend([p[a],t[a]])
        g.extend([p,t])
        self.pos.append((h-1)*mass-8*cross)
        # The complementary sum has projections psi-Pz-sum Pj and psi-Tz-sum Tj.
        a = [(0,1),(z+1,-1)] + [(col(j)+1,-1) for j in self.U]
        b = [(0,1),(z+2,-1)] + [(col(j)+2,-1) for j in self.U]
        rest = total(x*y*g[i][j] for i,x in a for j,y in b)
        if h==2:
            self.eq.append(rest)
        else:
            self.pos.append(left-8*rest)

    def project(self,key,g):
        if not self.split:
            return super().project(key,g)
        mask,k = key
        index = len(self.pos)
        h = super().project(mask,g,key)
        new = []
        for a,c,n in [(0,9,k),(1,36,3-k)]:
            use = [col(j)+a for j in self.U if (mask>>j & 1) != a]
            rest = h(0,0)-2*total(h(0,u) for u in use)+total(h(u,v) for u in use for v in use)
            if not n:
                self.eq.append(rest)
            else:
                new.append(n*g[0][0]-c*n*total(h(u,u) for u in use)-c*rest)
        self.pos[index:index] = new
        return h


def bound(system,cert):
    constant,err = residual(system,cert)
    def weight(key):
        if not system.split:
            return 10
        return 9 if key[0]=="g" and key[2]=="state" else 2
    error = sum(weight(k)*abs(err.get(j,0)) for k,j in system.ids.items())
    return constant,error


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("path_four.json.gz"),"rt") as source:
        table = json.load(source)
    for test in TESTS:
        print(test)
        constant,error = bound(Profile(test),table[test])
        if constant+error >= 0:
            raise ValueError((constant,error))
        print(f"0 <= weighted sum <= {constant} + {error} = {constant+error} < 0")
