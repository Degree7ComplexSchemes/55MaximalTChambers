"""Finite check of the two annular-cubic comparisons.

Run python d14graph_check.py with d14graph_annulus_input.json and
dec13_aux_six.py in the same directory. Python standard library only.
The geometric argument that the residues separate belongs to the proof.
"""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from itertools import combinations,product
from functools import lru_cache
from pathlib import Path
from dec13_aux_six import chart,P,leading,M1,M2
import json
if not __debug__: raise SystemExit('Assertions are required')
HERE=Path(__file__).resolve().parent
E=tuple(range(13));M3=[(i,j)for i in range(4)for j in range(4-i)]
def point(t):
 a,b,c,u,v,h,k=map(Q,t)
 assert a*a==b*b==c*c==1 and h.denominator==k.denominator==1
 return int(a),int(b),int(c),u,v,int(h),int(k)
def arcs(row):
 ids,cs=chart(row)
 H=dict(zip(P,row['heights']))
 eps=dict(zip(P,row['phase']))
 G=defaultdict(set)
 for tri in row['triangles']:
  for x,y,z in product((1,-1),repeat=3):
   p=[(i*x,j*y,(7-i-j)*z)for i,j in tri]
   ph=[(-1)**eps[i,j]*x**i*y**j*z**(7-i-j)for i,j in tri]
   edges=[tuple(sorted((p[i],p[j])))for i,j in combinations(range(3),2)if ph[i]!=ph[j]]
   if edges:
    a,b=edges
    G[a].add(b);G[b].add(a)
 assert all(len(G[e])==2 for e in G)
 which={}
 for comp in ids:
  now=comp;prev=None;rank=0
  while prev is None or now!=comp:
   assert now not in which
   which[now]=comp,rank
   rank+=1
   prev,now=now,next(v for v in sorted(G[now])if v!=prev)
 @lru_cache(None)
 def locate(p):
  sx,sy,sz,u,v,h,k=p
  values={a:H[a]-a[0]*u-a[1]*v for a in P}
  a,b=[m for m in P if values[m]==min(values.values())]
  assert h*(a[0]-b[0])+k*(a[1]-b[1])==0
  e=tuple(sorted((sx*i,sy*j,sz*(7-i-j))for i,j in (a,b)))
  return which[e]
 return ids,locate
def ratio(A,pts,samples):
 R=[pts[i+1]for i in A]
 a,b=samples
 assert a['annular'] and b['annular']
def level(o,pts,s,k):
 out={}
 for T in combinations(range(9),k):
  seq=[o[i] for i in T]
  value=leading([pts[i+1]for i in seq],M1 if k==3 else M2)
  assert value
  if k==3:
   for i in seq:value*=s[i]
  candidates=[]
  for j,x in enumerate(T):
   if x>0 and x-1 not in T:
    step=T[:j]+(x-1,)+T[j+1:]
    previous,sgn=out[step]
    candidates.append(previous+(sgn!=value))
  assert len(set(candidates))<=1
  out[T]=(candidates[0]if candidates else 0,value)
 return out
def residue(A,F,pts):
 a=A[0]
 s={i:(1 if i==a else F[a,i])for i in A}
 o=sorted(A,key=lambda i:sum(s[i]*s[j]*F[i,j]<0 for j in A if j!=i))
 assert o[0]==a and all(s[i]*s[j]*F[i,j]==1 for i,j in combinations(o,2))
 X=level(o,pts,s,3);Y=level(o,pts,s,6)
 U=V=None
 for T,(i,_)in X.items():
  C=tuple(k for k in range(9)if k not in T)
  j=Y[C][0]
  U={i+j,i+j+1}if U is None else U&{i+j,i+j+1}
  for B in combinations(C,3):
   C0=tuple(k for k in C if k not in B)
   diff=X[B][0]+X[C0][0]-j
   V={diff,diff+1}if V is None else V&{diff,diff+1}
 assert U and V
 residue=sorted({(a+b)%3 for a,b in product(U,V)})
 return dict(order=o,level3=''.join('+'if i>0 else '-'for h,i in X.values()),
   level6=''.join('+'if i>0 else '-'for h,i in Y.values()),U=sorted(U),V=sorted(V),residue=residue)
def result(pair,curve):
 g=curve['group'];row=curve['seed']
 assert row['orbits_in_class']==g
 ids,loc=arcs(row)
 pts=[point(p)for p in curve['points']]
 assert loc(pts[0])[0]==ids[0]
 assert {loc(p)[0]for p in pts[1:]}==set(ids[2:-1])
 F={(i,j):s for i,j,s in pair['frame']}
 assert all(leading([pts[0],pts[i+1],pts[j+1]],M1)==F[i,j]==-F[j,i] for i,j in combinations(E,2))
 out=(7,9,10,12) if g in (902,40)else(8,10,11,12)
 A=tuple(i for i in E if i not in out)
 assert len(set(sum(F[i,j]>0 for j in A if j!=i)for i in A))<9
 entry=next(s for s in curve['samples']if tuple(s['A'])==A)
 assert entry['annular'] and entry['external']is None
 B=point(entry['B'])
 assert loc(B)[0]==ids[1]
 J=[point(j)for j in entry['J']]
 assert len(J)==6 and all(loc(j)[0]==ids[-1] for j in J)
 ranks=[loc(j)[1]for j in J]
 assert all(i<j for i,j in zip(ranks,ranks[1:]))
 def value(p):return leading([p]+[pts[i+1]for i in A],M3)
 x=value(pts[0]);b=value(B)
 assert x and b==-x
 sig=[value(j)for j in J]
 assert all(s and s==-t for s,t in zip(sig,sig[1:]+sig[:1]))
 answer=dict(group=g,orbit=row['orbit_index'],A=A,missing=out,
             H_inner=x,H_container=b,H_J=sig,J_positions=ranks,**residue(A,F,pts))
 print(g,answer,flush=True)
 return answer
def main():
 d=json.loads((HERE/'d14graph_annulus_input.json').read_text())
 out=[]
 for pair in d['pairs']:
  l,r=[result(pair,c) for c in pair['curves']]
  assert not(set(l['residue'])&set(r['residue']))
  out.extend([l,r])
 (HERE/'d14graph_annulus_check.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
