from d14graph_check import *
from fractions import Fraction
# Same signed-edge traversal as d14graph_tropic.basis.
def basis(row):
 ids,cs=chart(row)
 points=[(i,j)for i in range(8) for j in range(8-i)]
 phase=dict(zip(points,row['phase']))
 links=defaultdict(set)
 for tri in row['triangles']:
  for sx in (1,-1):
   for sy in (1,-1):
    for sz in (1,-1):
     a=[(sx*i,sy*j,sz*(7-i-j))for i,j in tri]
     labels=[(-1)**phase[i,j]*sx**i*sy**j*sz**(7-i-j)for i,j in tri]
     edges=[tuple(sorted((a[i],a[j])))for i,j in combinations(range(3),2) if labels[i]!=labels[j]]
     if edges:
      i,j=edges
      links[i].add(j);links[j].add(i)
 def chain(comp):
  now=comp;prev=None;out=[]
  while prev is None or now!=comp:
   out.append(now)
   n=next(e for e in sorted(links[now])if e!=prev)
   prev,now=now,n
  return out
 def sg(x):return int(x>0)-int(x<0)
 def samples(comp):
  arcs=chain(comp)
  output=[]
  for k,e in enumerate(arcs):
   pair=next((m[1:]for m in cs[comp]if m[0]==e),None)
   if pair is None:continue
   p,q=e
   s,t=pair
   for u in (17,313,503,701,983):
    v=(1009-u)*s[0]+u*t[0];w=(1009-u)*s[1]+u*t[1]
    output.append((k,tuple(sg(a+b) for a,b in zip(p,q))+(Fraction(v,1009),Fraction(w,1009),0,0)))
  return output
 return ids,cs,samples(ids[1]),samples(ids[-1])

from dec13_lower51 import lead
from dec13_aux_six import marks
from random import Random
def setup(g):
 r=next(t for t in json.load(open("abel53_halfplanes.json")) if t['group']==g)
 row=next(t for t in json.load(open("input/tcurve_class_representatives.json"))["classes"] if t['orbit_index']==r['orbit'])
 ids,cs,b,J=basis(row)
 n=len(J)//2
 assert all(J[i][1][:3]==tuple(-k for k in J[i+n][1][:3]) and J[i][1][3:]==J[i+n][1][3:] for i in range(n))
 ps=list(map(point,r["points"]));loc=arcs(row)[1]
 return ps,b,J,cs,[loc(p)[0]for p in ps]
def m(p):
 return (*p[:3],int(p[3]*1009),int(p[4]*1009),*p[-2:])
