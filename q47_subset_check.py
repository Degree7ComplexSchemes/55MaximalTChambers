"""Independent leading determinant algorithm for the annulus check.
Subset expansion, without the assignment dual or the tight-matrix determinant.
Uses only q47_annulus.json, and the signed chart to regenerate cofactor samples.
"""
from itertools import product,combinations
from fractions import Fraction
from math import comb
from random import Random
from pathlib import Path
import json
from dec13_aux_six import chart,marks
if not __debug__:raise SystemExit('Assertions required')
def pm(n):return int(n>0)-int(n<0)
M=[(i,j,4-i-j) for i in range(5) for j in range(5-i)]
def convert(v):
 x,y,z,a,b,c,d=map(Fraction,v)
 assert all(h.denominator==1 for h in (x,y,z,a*1009,b*1009,c,d))
 return (int(x),int(y),int(z),int(1009*a),int(1009*b),int(c),int(d))
def mono(p,r):
 x,y,z,u,v,h,k=p
 a,b,c=r
 return u*a+v*b,x**a*y**b*z**c*(1<<(h*a+k*b+4*max(0,-h,-k)))
def polar(p,q,r,m):
 z=[]
 for a in product(*(range(i+1)for i in r)):
  if sum(a)!=m:continue
  b=tuple(i-j for i,j in zip(r,a))
  u,s=mono(p,a);v,t=mono(q,b)
  z.append((u+v,s*t*comb(r[0],a[0])*comb(r[1],a[1])*comb(r[2],a[2])))
 h=max(u for u,c in z)
 return h,sum(c for u,c in z if u==h)
def join(terms):
 h=max(v for v,c in terms)
 return h,sum(c for v,c in terms if v==h)
def minors(rows):
 # mask of currently occupied columns, largest weight and signed sum
 cur={0:(0,1)}
 for row in rows:
  nxt={}
  for mask,(h,c) in cur.items():
   left=((1<<len(row))-1)^mask
   while left:
    lo=left&-left;left-=lo
    j=lo.bit_length()-1;w,d=row[j]
    key=mask|lo; value=h+w
    r=nxt.get(key)
    if r and r[0]>value:continue
    coeff=d*c if (mask>>(j+1)).bit_count()%2==0 else -d*c
    if r and r[0]==value:coeff+=r[1]
    nxt[key]=(value,coeff)
  cur=nxt
 return cur
def row(p):return [mono(p,r)for r in M]
def signed(Q,i):
 w,c=Q[32767^(1<<i)]
 return w,(-1)**i*c
def ev(Q,R):
 return join([(h+k,c*d)for (h,c),(k,d)in zip(Q,R)])[1]
def line(p,q,r):
 z=[]
 for a,b,c in [(0,1,2),(1,2,0),(2,0,1)]:
  for e,i,j in [(1,b,c),(-1,c,b)]:
   m=[mono(T,tuple(int(k==d)for k in range(3)))for T,d in zip([p,q,r],[a,i,j])]
   z.append((sum(v for v,c0 in m),e*m[0][1]*m[1][1]*m[2][1]))
 return pm(join(z)[1])
doc=json.loads(Path('q47_annulus.json').read_text())
data=json.loads(Path('input/tcurve_class_representatives.json').read_text())['classes']
checked=set()
for z in doc:
 record=next(r for r in data if r["orbit_index"]==z['orbit'])
 g=z["group"]
 W=z["marks_from_bridge"]
 P=list(map(convert,W['lifted_marks']))
 I,*E=P[:14];a,t,b,k=P[14:]
 if g not in checked:
  ids,cs=chart(record)
  # Compute *all* sixteen deletion signs by one rectangular expansion in
  # transposed form. Re-draw if any leading signed sums cancel.
  ids=[ids[0],*ids[2:-1],ids[1],ids[-1]]
  rng=Random(11)
  pol=[0]*16
  for j in range(100):
   values=list(map(convert,marks(ids,cs,rng)))
   D=minors(list(zip(*[row(v)for v in values])))
   for i in range(16):
    s=(-1)**i*pm(D[65535^(1<<i)][1])
    if s:assert not pol[i] or pol[i]==s;pol[i]=s
   if all(pol):break
  assert all(pol)
  perm=sorted(range(13),key=lambda i:sum(line(I,values[h+1],values[i+1])>0 for h in range(13) if h!=i))
  # Confirm order even in the presence of potential tie cancellations
  assert all(line(I,values[i+1],values[h+1])==1 for i,h in combinations(perm,2))
  assert [pol[v]*pol[-1] for v in [0,*[j+1 for j in perm],14,15]]==z['polarization']
  checked.add(g)
 X=(*z['lift'],*map(Fraction,z['center']),0,0)
 assert all(line(X,u,v)>0 for u,v in combinations(E,2))
 for l in (t,k):
  Q=minors([row(v)for v in [*E,l]])
  poly=[signed(Q,i)for i in range(15)]
  s=pm(ev(poly,row(I)));assert s
  assert all(pm(ev(poly,[polar(a,b,r,j)for r in M]))==s for j in range(5))
  if l==t:assert [[i,j,u,c]for (i,j,_),(u,c)in zip(M,poly)]==W['coefficients']
 print('subset replay OK',g,z['seed'],flush=True)
