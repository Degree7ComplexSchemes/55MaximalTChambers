"""Sufficient bridges for marked quartic pencils via signed exterior chords."""
from fractions import Fraction
from math import comb
from itertools import product
from q46pencil import setup,lead,Random,marks
from dec13_lower51 import maximizing_face,determinant,sg
from functools import lru_cache
def integral(p):
    assert all((1009*q).denominator==1 for q in p[3:5])
    return (*p[:3],int(1009*p[3]),int(1009*p[4]),*p[5:])
mon=tuple((a,b,4-a-b) for a in range(5) for b in range(5-a))
exponent=tuple(tuple(product(*(range(k+1) for k in m))) for m in mon)
def power(p,m):
    a,b,c=m;x,y,z,u,v,h,k=p
    return a*u+b*v,x**a*y**b*z**c*(1<<(a*h+b*k+4*(abs(h)+abs(k))))
@lru_cache(None)
def row(p): return tuple(power(p,m) for m in mon)
@lru_cache(None)
def polarized(p,q,j):
    out=[]
    for m,decomp in zip(mon,exponent):
        l=[]
        for coef in decomp:
            if sum(coef)!=j:continue
            w,a=power(p,coef)
            v,b=power(q,tuple(i-k for i,k in zip(m,coef)))
            for i,k in zip(m,coef):a*=comb(i,k)
            l.append((w+v,a*b))
        z=max(w for w,a in l)
        out.append((z,sum(a for w,a in l if w==z)))
    return tuple(out)
class Quartic:
    def __init__(self,S,X):
        self.rows=list(map(row,S))
        self.sign=1
        self.sign=-self.det(row(X))
        if not self.sign: raise ValueError('indecisive sign at inner oval')
    def det(self,t):
        rows=self.rows+[t]
        g=maximizing_face([[w for w,x in r] for r in rows])
        return self.sign*sg(determinant([[v if not y else 0 for (w,v),y in zip(r,a)] for r,a in zip(rows,g)]))
    @lru_cache(None)
    def at(self,p):return self.det(row(p))
    def chord(self,a,b):
        return [self.at(a),*[self.det(polarized(a,b,i)) for i in [3,2,1]],self.at(b)]
def neg(p):return tuple(-x for x in p[:3])+p[3:]
def probe(g,seed=0,width=15):
    ps,b,J,cs,l=setup(g)
    if seed:ps=marks(l,cs,Random(seed))
    S=list(map(integral,ps[1:]))
    X=integral(ps[0]);B=[integral(t[1]) for t in b]
    JT=[integral(t[1]) for t in J]
    n=len(JT)//2
    orig=J;J=JT[::5]
    vals=[lead(S+[a,c],4)*lead(S+[X,B[0]],4) for a,c in zip(J,J[1:]+J[:1])]
    if not any(vals):return []
    pos=next(i for i,v in enumerate(vals) if v<0 and vals[i-1]>0)
    out=[]
    for delta in [0,1,-1,2,-2,3,-3,4,-4,5,-5]:
        idx=5*pos+delta
        try: H=Quartic(S+[JT[idx]],X)
        except ValueError:continue
        for d in [1,-1,3,-3,6,-6]:
            t=idx+d
            if H.at(JT[t])!=1:continue
            opts=[[k for k in range(1,width+1) if H.at(JT[idx+k*s])==-1][:8] for s in (-1,1)]
            ok=False
            for a,b in product(*opts):
                if not (idx-a<t<idx+b and orig[idx-a][0]<orig[t][0]<orig[idx+b][0]):continue
                p,q=JT[idx-a],JT[idx+b]
                if H.chord(p,q)!=[-1]*5:continue
                for ib,V in enumerate(B[::5]):
                    try:G=Quartic(S+[V],X)
                    except ValueError:continue
                    if G.chord(p,q)==[-1]*5:
                        out.append(dict(group=g,seed=seed,index=idx,negative=(idx-a,idx+b),positive=t,B=ib*5))
                        ok=True;break
                if ok:break
            if ok: break
    return out
if __name__=='__main__':
    for g in [1650,808,32,8,4,1]:
        print(g,probe(g),flush=True)
