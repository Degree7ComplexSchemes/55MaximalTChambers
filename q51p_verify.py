"""Independent checking of the nine truncated cubic endpoints. No LP needed."""
from itertools import combinations
import json,q49strip as q
if not __debug__:raise RuntimeError('Enable assertions')
def upper(p):return 2*p[0]+5*p[1]>=20
def gap(H,T,v):
 a,b,c=T
 d=q.area(a,b,c)
 return abs(d)*H[v]-(1 if d>0 else -1)*(H[a]*q.area(v,b,c)+H[b]*q.area(a,v,c)+H[c]*q.area(a,b,v))
def polynomial(rows,j):
 return sorted((i,h,-1 if s else 1) for (i,k),(h,s) in rows.items()if k==j and 2*i+5*j<=20)
def check(r):
 n,g,axis=r['orbit'],r['g'],r['axis']
 assert sorted(axis)==[0,1,2] and q.group[n]==g
 H=dict(zip(q.P7,r['h'],strict=True))
 s=dict(zip(q.P7,r['ph'],strict=True))
 assert all(type(v)==int for v in H.values()) and set(s.values())=={0,1}
 T=sorted(tuple(sorted(map(tuple,t)))for t in r['triangles'])
 assert len(T)==len(set(T))==49
 assert all(abs(q.area(*t))==1 for t in T)
 assert min(gap(H,t,p)for t in T for p in H if p not in t)>=1
 assert set(q.actual_twists(T,s))==q.encode(q.T['orbits'][n],axis)
 E={p:max(0,2*p[0]+5*p[1]-20)for p in H}
 assert min(gap(E,t,p)for t in T for p in H if p not in t)>=0
 G=[t for t in T if all(upper(p)for p in t)]
 F=[t for t in T if all(E[p]==0 for p in t)]
 assert len(G)==15 and len(F)==34
 L={p:int(p==(0,4))for p in H if E[p]==0}
 assert min(gap(L,t,p)for t in F for p in L if p not in t)>=0
 assert sum((0,4)in t for t in F)==3
 assert s[0,4]==0 and s[2,3]==s[5,2]==1
 rows={p:(H[p],s[p])for p in H}
 (i0,h0,a0),(i1,h1,a1),(i2,h2,a2)=polynomial(rows,3)
 assert (i0,i1,i2)==(0,1,2) and h2+h0>2*h1
 for t,u in [(h1-h0,-a1*a0),(h2-h1,-a1*a2)]:
  B=polynomial(rows,2)
  l=min(h-t*i for i,h,z in B)
  assert sum(z*u**i for i,h,z in B if h-t*i==l)>0
 print('PASS',n,g,'49 triangles, 34 far, 15 corner, 31 cubic; A and B signs OK')
 return G,{p:s[p]for p in H if upper(p)}
if __name__=='__main__':
 R=json.load(open('q51p_endpoints.json'))
 assert len(R)==9 and {r['orbit']for r in R}=={n for n,g in q.group.items() if g in (1,8)}
 ref=check(R[0])
 for r in R[1:]:assert check(r)==ref
 print('PASS all nine have the same signed corner')
