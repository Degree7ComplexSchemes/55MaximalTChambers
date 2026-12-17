"""Independent exact finite-scale check of the two rational net words.
Uses integer Bernstein subdivision on positive and negative real half-lines.
The full 70 simple root intervals account for all five polynomial degrees.
This checks two specializations only. See q50net.py for the germ proof.
"""
if not __debug__:raise RuntimeError("Enable assertions")
import math,sys
from q50rows import table
from q50net import words
def plus(*us):
 w=[0]*max(map(len,us))
 for u in us:
  for j,k in enumerate(u):w[j]+=k
 return w
def mult(a,*us):
 w=[a]
 for u in us:
  y=[0]*(len(w)+len(u)-1)
  for i,r in enumerate(w):
   for j,s in enumerate(u):y[i+j]+=r*s
  w=y
 return w
def der(a):return [j*r for j,r in enumerate(a)][1:]
def div(a,b):
 c=[0]*(len(a)-len(b)+1)
 for i in reversed(range(len(c))):
  c[i],r=divmod(a[i+len(b)-1],b[-1]);assert not r
  for j,t in enumerate(b):a[i+j]-=c[i]*t
 assert not any(a)
 return c
def bern(a,sg):
 v=[k*sg**j*math.factorial(j)*math.factorial(len(a)-1-j)for j,k in enumerate(a)]
 g=math.gcd(*v);return tuple(x//g for x in v)
def var(a):
 s=[k>0 for k in a if k]
 return sum(r!=t for r,t in zip(s,s[1:]))
def half(a):
 l=[];r=[]
 while a:
  l.append(a[0]<<(len(a)-1));r.append(a[-1]<<(len(a)-1))
  a=[x+y for x,y in zip(a,a[1:])]
 assert l[-1]
 def norm(v):
  m=min((p & -p).bit_length() for p in v if p)-1
  return [k>>m for k in v]
 return norm(l),norm(r[::-1])
def isol(c,b,dep=0):
 assert dep<1800
 p={k:v for k,v in c.items()if var(v)}
 if not p:return ''
 if len(p)==1 and var(next(iter(p.values())))==1:
  key=next(iter(p.keys()))
  if key!='A':return key
  if all(k<0 for k in b):return key
  assert not all(k>0 for k in b)
 u={};v={}
 for k,a in p.items():u[k],v[k]=half(a)
 x,y=half(b) if 'A' in p else ((),())
 return isol(u,x,dep+1)+isol(v,y,dep+1)
sys.setrecursionlimit(2200)
for n,w in zip((24854,24827),words):
 for k in [12,24]:
  D,C,B,A=[[(-1 if v[0]=='-' else 1)<<(k*(160-int(v[1:]))) for v in row.split()]for row in table[n][:4]]
  P=plus(mult(3,A,C),mult(-1,B,B))
  Q=plus(mult(2,B,B,B),mult(-9,A,B,C),mult(27,A,A,D))
  Delta=div(plus(mult(-4,P,P,P),mult(-1,Q,Q)),mult(27,A,A))
  temp=plus(mult(3,der(P),Q),mult(-2,der(Q),P))
  assert temp[-1]==0
  W=div(temp[:-1],A)
  H=dict(A=A,W=W,P=P,Q=Q,D=Delta)
  assert all(v[0] and v[-1]for v in H.values())
  m,p=[isol({a:bern(v,j)for a,v in H.items()},bern(B,j))for j in [-1,1]]
  res=m[::-1]+p; i=res.index('A',res.index('A',res.index('A')+1)+1)
  assert len(res)==70 and res[i:]+res[:i]==w
  print('PASS',n,'r=2^-'+str(k),len(res))
  print(res[i:]+res[:i])
