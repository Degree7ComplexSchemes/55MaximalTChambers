"""Explicit integer full end triangulations for q49outer.md. Run with assertions enabled."""
import q49strip as q
from itertools import combinations
if not __debug__:raise RuntimeError("Assertions required")
M=100000
for n in (24903,21819):
 b,h,z=q.lift(n)
 s={v:b[v] for v in h}
 p=q.P7
 for i,j in p:
  if (i,j) not in h:
   h[i,j]=100*(7*i*i+j*i)
   s[i,j]=(i+1 if j==0 else i*j)%2
 e={v:(1,0,0,0,1,4,9,16)[v[1]] for v in p}
 H={v:h[v]+M*e[v] for v in p}
 def gap(T,a,b,c,v):
  return T[v]*abs(q.area(a,b,c))-(1 if q.area(a,b,c)>0 else -1)*(T[a]*q.area(v,b,c)+T[b]*q.area(a,v,c)+T[c]*q.area(a,b,v))
 tri=[t for t in combinations(p,3) if q.area(*t) and all(gap(H,*t,v)>0 for v in p if v not in t)]
 assert len(tri)==49 and all(abs(q.area(*t))==1 for t in tri)
 assert sorted(t for t in tri if all(1<=j<=3 for i,j in t))==sorted(z)
 assert min(gap(e,*t,v) for t in tri for v in p if v not in t)>=0
 assert q.encode(q.actual_twists(tri,s))==q.encode(q.T['orbits'][n])
 print(n,q.group[n],'triangles',len(tri),'min gap',min(gap(H,*t,v) for t in tri for v in p if v not in t),'twists',sorted(q.actual_twists(tri,s)))
