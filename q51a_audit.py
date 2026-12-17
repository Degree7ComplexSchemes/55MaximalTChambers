"""Independent exact integer subdivisions of the two proposed truncated cubic nets."""
import math,sys,json
if not __debug__:raise RuntimeError("Enable assertions")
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
 assert dep<4200
 p={k:v for k,v in c.items()if var(v)}
 if not p:return ''
 if len(p)==1 and var(next(iter(p.values())))==1:
  key=next(iter(p.keys()))
  if key!='A':return key
  if all(k>0 for k in b):return key
  assert not all(k<0 for k in b)
 u={};v={}
 for k,a in p.items():u[k],v[k]=half(a)
 x,y=half(b) if 'A' in p else ((),())
 return isol(u,x,dep+1)+isol(v,y,dep+1)
sys.setrecursionlimit(5000)

expected={
23570:"WDWDWDWDQWQDWDWDWDWDWDWDWDWDWDWAQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQ",
24855:"WAQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQDWDWDWDWDWDWDWDQWQDWDWDWDWDWDW"
}
def word(r,k):
 pts=[(i,j)for i in range(8)for j in range(8-i)]
 H=dict(zip(pts,r['h'],strict=True));s=dict(zip(pts,r['ph'],strict=True))
 D,C,B,A=[[(-1)**s[i,j]<<(k*(max(H.values())-H[i,j])) for i in range(8-j)if 2*i+5*j<=20] for j in range(4)]
 assert [len(f)-1 for f in [A,B,C,D]]==[2,5,6,7]
 P=plus(mult(3,A,C),mult(-1,B,B))
 Q=plus(mult(2,B,B,B),mult(-9,A,B,C),mult(27,A,A,D))
 Delta=div(plus(mult(-4,P,P,P),mult(-1,Q,Q)),mult(27,A,A))
 temp=plus(mult(3,der(P),Q),mult(-2,der(Q),P))
 assert temp[-1]==0
 W=div(temp[:-1],A)
 E=dict(A=A,W=W,P=P,Q=Q,D=Delta)
 for v in E.values():
  while v and not v[-1]:v.pop()
 assert all(v[0] and v[-1]for v in E.values())
 assert [len(v)-1 for v in E.values()]==[2,18,10,15,22]
 assert [v[-1]>0 for v in E.values()]==[False,True,False,False,True]
 assert A[0]<0 and B[-1]<0 and P[-1]==-B[-1]**2 and Q[-1]==2*B[-1]**3
 assert s[0,4]==0 and s[2,3]==s[5,2]==1
 assert r['axis']==[2,0,1] and r['g']==(1 if r['orbit']==24855 else 8)
 assert all(k0 in (0,1)for k0 in s.values())
 # Homogenized A has a double root at infinity, hence the denominator
 # -27 A^2 Delta has an exact fourth order zero there. The W from
 # 3P'Q-2PQ' has homogeneous degree 23, so it has order three there.
 assert len(temp[:-1])>=21 and all(x==0 for x in temp[21:]) and temp[20]
 assert len(mult(-27,A,A,Delta))==27
 assert (P[-1]<0 and Delta[-1]>0) # J tends to positive infinity on both sides.
 m,p=[isol({a:bern(v,j)for a,v in E.items()},bern(B,j))for j in [-1,1]]
 res=m[::-1]+p
 assert len(res)==sum(len(v)-1 for v in E.values())==67
 assert res==expected[r['orbit']]
 assert (m.count('A'),p.count('A'))==((2,0)if r['orbit']==24855 else (0,2))
 print("PASS",r['orbit'],"r=2^-"+str(k),"B(A finite)=++ B(1,0)=- J(infinity)=+pole4",res,flush=True)
if __name__=='__main__':
 rows=[r for r in json.load(open('q51p_endpoints.json'))if r['orbit']in expected]
 assert sorted(r['orbit']for r in rows)==[23570,24855]
 for r in rows:
  for k in [8,12,24,48]:word(r,k)
