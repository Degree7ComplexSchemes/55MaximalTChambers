"""Reconstruct the two ordered six-point configurations from the homogeneous T-curves.
No complex-orientation algorithm or mark table is used. Run with assertions on.
"""
from collections import defaultdict, Counter
from fractions import Fraction
from itertools import combinations, product
from math import lcm
from random import Random
from pathlib import Path
import json
if not __debug__: raise RuntimeError('Please enable assertions')
BASE=Path(__file__).resolve().parent
P=[(i,j) for i in range(8) for j in range(8-i)]
T=list(combinations(range(6),3))
D=list(combinations(range(6),5))
M1=[(1,0),(0,1),(0,0)]
M2=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
M4=[(i,j) for i in range(5) for j in range(5-i)]
def parity(v):return -1 if sum(i>j for i,j in combinations(v,2))%2 else 1
def sgn(v):return (v>0)-(v<0)
def fmt(s):return ''.join('+' if a==1 else '-' if a==-1 else '0' for a in s)
def components(graph):
 ans={}
 for u in sorted(graph):
  if u in ans:continue
  ans[u]=u; queue=[u]
  for v in queue:
   for w in sorted(graph[v]):
    if w not in ans:
     queue.append(w);ans[w]=u
 return ans
def neg(v):return tuple(-x for x in v)
def antip(e):return tuple(sorted(map(neg,e)))
def chart(row):
 H=dict(zip(P,row['heights'],strict=True));phase=dict(zip(P,row['phase'],strict=True))
 G=defaultdict(set); B=defaultdict(set); faces=defaultdict(list)
 label={}; candidates=defaultdict(list)
 assert len(row['triangles'])==49
 for tri in row['triangles']:
  a,b,c=map(tuple,tri)
  dx,dy=b[0]-a[0],b[1]-a[1];ex,ey=c[0]-a[0],c[1]-a[1];disc=dx*ey-dy*ex
  assert abs(disc)==1
  u=((H[b]-H[a])*ey-(H[c]-H[a])*dy)//disc
  v=((H[c]-H[a])*dx-(H[b]-H[a])*ex)//disc
  assert all(H[z]-H[a]>u*(z[0]-a[0])+v*(z[1]-a[1]) for z in P if z not in (a,b,c))
  for sx,sy,sz in product((-1,1),repeat=3):
   def point(p):return (sx*p[0],sy*p[1],sz*(7-sum(p)))
   for p in (a,b,c):
    l=(-1)**phase[p]*sx**p[0]*sy**p[1]*sz**(7-sum(p))
    assert label.setdefault(point(p),l)==l
    G[point(p)]
   hits=[]
   for p,q in combinations(sorted((a,b,c)),2):
    i,j=point(p),point(q); e=tuple(sorted((i,j)))
    faces[e].append((u,v))
    if label[i]==label[j]:G[i].add(j);G[j].add(i)
    else:hits.append(e)
   if hits:
    i,j=hits;B[i].add(j);B[j].add(i)
 assert len(faces)==588 and all(len(v)==2 for v in faces.values())
 assert all(len(v)==2 for v in B.values())
 reg=components(G);cir=components(B);adj=defaultdict(set);sides=defaultdict(set)
 assert len(set(cir.values()))==31 and len(set(reg.values()))==32
 for e,k in cir.items():
  i,j=sorted([reg[t] for t in e])
  sides[k].add((i,j));adj[i].add(k);adj[j].add(k)
  u,v=faces[e];p,q=e
  if u!=v and all(p[j] or q[j] for j in range(3)):
   candidates[k].append((e,u,v))
 assert all(len(v)==1 for v in sides.values())
 J,=[k for k in sides if k==cir[antip(k)]]
 central,=[r for r in next(iter(sides[J])) if label[r]==1]
 def other(k,r):
  i,j=next(iter(sides[k]));assert r in (i,j);return j if r==i else i
 outer=sorted(adj[central]-{J})
 N,=[k for k in outer if len(adj[other(k,central)])==2]
 inner,=adj[other(N,central)]-{N}
 ids=[inner,N,*[k for k in outer if k!=N],J]
 assert len(ids)==16 and len(set(ids)|{cir[antip(k)] for k in ids})==31
 assert all(candidates[k] for k in ids)
 return ids,candidates
def marks(ids,candidates,rng):
 out=[]
 for key in ids:
  (p,q),r,s=rng.choice(sorted(candidates[key]))
  alpha=Fraction(rng.randrange(1,1008),1009)
  u,v=[r[i]+alpha*(s[i]-r[i]) for i in (0,1)]
  h=rng.randrange(-3,4);sx,sy,sz=[sgn(a+b) for a,b in zip(p,q)]
  out.append((sx,sy,sz,u,v,h*(abs(q[1])-abs(p[1])),h*(abs(p[0])-abs(q[0]))))
 return out
def leading(points,m):
 n=len(m);assert n==len(points);degree=max(a+b for a,b in m)
 scale=lcm(*(v.denominator for p in points for v in p[3:5]))
 vals=[];coeffs=[]
 for sx,sy,sz,u,v,h,k in points:
  vals.append([int(scale*u)*a+int(scale*v)*b for a,b in m])
  w=[h*a+k*b for a,b in m];shift=min(w)
  coeffs.append([sx**a*sy**b*sz**(degree-a-b)*(1<<(r-shift)) for r,(a,b) in zip(w,m)])
 # DP retains the sum of the terms of maximum weight, including cancellations.
 dp={0:(0,1)}
 for i in range(n):
  nxt={}
  for mask,(d,c) in dp.items():
   todo=(1<<n)-1-mask
   while todo:
    bit=todo&-todo;todo-=bit;j=bit.bit_length()-1;key=mask+bit
    new=d+vals[i][j]
    if key in nxt and nxt[key][0]>new:continue
    term=c*coeffs[i][j]*(-1 if (mask>>(j+1)).bit_count()%2 else 1)
    nxt[key]=(new,term+(nxt[key][1] if key in nxt and nxt[key][0]==new else 0))
  dp=nxt
 return sgn(dp[(1<<n)-1][1])
def endpoint(row):
 ids,candidates=chart(row);rng=Random(13122026)
 cofs=[0]*16;trials=[0]*16
 for k in range(1,201):
  m=marks(ids,candidates,rng)
  for i in range(16):
   if not cofs[i]:
    cofs[i]=(-1)**i*leading(m[:i]+m[i+1:],M4)
    trials[i]=k
  if all(cofs):break
 assert all(cofs)
 cofs=[w*cofs[-1] for w in cofs]
 assert cofs[:2]==[1,1] and cofs.count(-1)==6
 for j in range(1,201):
  m=marks(ids,candidates,rng)
  def br(i,k):return leading([m[0],m[i],m[k]],M1)
  inds=range(2,15);A=sorted(inds,key=lambda i:sum(br(i,k)<0 for k in inds if k!=i))
  if not all(br(i,k)==1 for i,k in combinations(A,2)):continue
  packet=[i for i in A if cofs[i]<0];pts=[m[i] for i in packet]
  W=leading(pts,M2)
  s=tuple(leading([pts[i] for i in t],M1) for t in T)+tuple(leading([m[0]]+[pts[i] for i in t],M2) for t in D)
  if W and all(s):break
 assert W and all(s)
 print(row['orbit_index'],fmt(cofs),trials,j,fmt(cofs[i] for i in A),W,fmt(s),flush=True)
 return dict(orbit=row['orbit_index'],group=row['orbits_in_class'],component_edges=ids,cofactor_signs=fmt(cofs),
             quartic_trials=trials,mark_trial=j,exterior_order=A,negative_positions=packet,det=W,signs=fmt(s),
             marks=[[str(t) for t in p] for p in m]),s

def line_permitted(t,s,w):
 outside=sorted(set(range(6))-set(t))
 a,b,c=t
 def bracket(i,j,k):
  seq=(i,j,k)
  return parity(seq)*s[T.index(tuple(sorted(seq)))]
 det=-parity([*t,*outside])*bracket(*outside)
 for l in outside:
  if not bracket(a,b,l)==bracket(a,c,l)==bracket(b,c,l):return False
  det*=bracket(a,b,l)
 if det!=w:return False
 for i,j in combinations(outside,2):
  seq=(*t,i,j)
  if parity(seq)*bracket(a,b,i)*bracket(a,b,j)!=s[20+D.index(tuple(sorted(seq)))]:return False
 return True
def conic_permitted(z,s,w):
 j,=set(range(6))-set(z)
 return all(s[T.index(a)]>0 for a in combinations(z,3)) and all(s[25-i]==w*(-1)**(i>j) for i in range(6) if i!=j)
def reach(start,w):
 seen={start};queue=[start]; edges=0
 for s in queue:
  for j,t in enumerate(T+D):
   if not (line_permitted if j<20 else conic_permitted)(t,s,w):continue
   nxt=s[:j]+(-s[j],)+s[j+1:]
   edges+=1
   if nxt not in seen:seen.add(nxt);queue.append(nxt)
 return seen,edges//2
def main():
 data=json.loads((BASE/'input/tcurve_class_representatives.json').read_text())
 ends=[]; sets=[]
 for g in (6026,248):
  row,=[r for r in data['classes'] if r['signature_witness_id']=='tc:42' and r['orbits_in_class']==g]
  out,s=endpoint(row)
  seen,edges=reach(s,out['det'])
  out.update(reached=len(seen),edges=edges,states=sorted(fmt(v) for v in seen))
  sets.append(seen);ends.append(out)
  print('graph',len(seen),edges)
 assert ends[0]['det']==ends[1]['det'] and not sets[0]&sets[1]
 print('PASS two disjoint sets for order-preserving matching. Reversal impossible by W.')
 (BASE/'dec13_aux_receipt.json').write_text(json.dumps(ends,indent=2))
if __name__=='__main__':main()

