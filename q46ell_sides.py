from q46ell_graft import *
from collections import defaultdict
def spread(H,q):
 byedge=defaultdict(list)
 for x,t in q.items():
  for e in combinations(t,2):byedge[e].append(x)
 Y=[min(q)];hems={Y[0]:1}
 for x in Y:
  for e in combinations(q[x],2):
   for y in byedge[e]:
    if x==y:continue
    a=compat(H,q,x,y,e,hems[x])
    (h,)=[h for h in [1,-1] if all((v-w)%4==0 for v,w in zip(compat(H,q,y,x,e,h)[1],a[1]))]
    if y not in hems:Y.append(y);hems[y]=h
    assert hems[y]==h
 assert set(hems)==set(q)
 return hems
def hsign(H,q,hems,X,S):
 tests=[]
 for x,t in q.items():
  a,b,c=t;u,v=sub(b,a),sub(c,a)
  if any(x[i]==X[i]for i in range(2)):continue
  angles=[]
  for i in range(2):
   if X[i]>x[i]:angles.append(4*int(S[i]>0));continue
   j,l=solve(u,v,(1-i,i))
   angles.append((2*hems[x]+4*int(H[b][1]*H[a][1]<0))*j+(-3*hems[x]+4*int(H[c][1]*H[a][1]<0))*l)
  r=(angles[1]-angles[0])%8
  if r not in (0,4):tests.append(1 if r<4 else -1)
 assert tests and len(set(tests))==1,tests
 return tests[0]
def fsign(F,q,hems):
 # Real roots of Y/X=R^t, choose generic intersection with bounded tropical arms,
 # explicitly include unbounded arms by extending one local n.
 def test(t):
  t=Q(t);ans=0;seen=set();cost=0
  assert not any(w[1]-w[0]==t for w in q)
  for x,tri in q.items():
   for e in combinations(tri,2):
    i,j=e;d=sub(j,i)
    a,=set(tri)-set(e)
    n=(-d[1],d[0])
    if dot(n,sub(a,i))>0:n=mul(n,-1)
    k0=n[1]-n[0]
    if k0==0:continue
    r=(t-x[1]+x[0])/k0
    if r<=0:continue
    y=add(x,mul(n,r))
    if set(leading(F,y))!=set(e):continue
    if e in seen:continue
    seen.add(e);cost+=abs(k0)
    y=add(x,n)
    d,k=reprk(e,n);c=-Q(F[i][1],F[j][1])
    j0,l=solve(d,k,(-1,1))
    phase=compat(F,q,x,y,e,hems[x])[0]
    assert l==k0
    for z in [1,-1]:
     if sg(c)**int(j0)*z**int(l)==1:ans+=phase*z*sg(k0)
  assert cost==7
  return ans
 A=[test(Q(z*1009,127))for z in [-33073,-1321,-1,1,1223,39991]]
 assert len(set(A))==1 and abs(A[0])==1,A
 return A[0]
def center(g,seed):
 ps,b,J,cs,pi,F=trial(g,seed)
 W=sorted({w for e,u,v in cs[pi[0]] for w in (u,v)})
 rng=Random(97);m=[rng.randrange(20000,33000)for w in W]
 X=tuple(Q(1009*sum(q*w[i]for q,w in zip(m,W)),sum(m))for i in range(2))
 S=tuple(sg(a)for a in pi[0][0])
 assert leading(F,X)==[(2,2)] and all(S) and S[2]==1
 return X,S
def sides(g,seed,idx):
 H,F,q,marked=sample(g,idx,seed);X,S=center(g,seed)
 h=spread(H,q)
 s=hsign(H,q,h,X,S)
 z=triangles(F)
 f=spread(F,z);u=fsign(F,z,f)
 return {x:s*v for x,v in h.items()},{x:u*v for x,v in f.items()}
def betas(g,seed,idx):
 H,F,q,marked=sample(g,idx,seed)
 h=spread(H,q); X,S=center(g,seed);sgn=hsign(H,q,h,X,S)
 L={(0,0):(X[0],-S[0]),(1,0):(0,1)}
 return [-sgn*h[min(x for x,t in q.items()if U in t)]*branch(H,L,q,[],U) for U in core]
def unsplit(g,seed,idx):
 H,F,q,marked=sample(g,idx,seed)
 h=spread(H,q); X,S=center(g,seed);sgn=hsign(H,q,h,X,S)
 return [sgn*h[min(x for x,t in q.items()if U in t)]*branch(H,F,q,marked,U) for U in core]
if __name__=='__main__':
 from q46top_bridge_check import TABLE
 values=[]
 for g,s,i,j,k,b in TABLE:
  if g==8 and s==2:continue
  r=betas(g,s,j);u=unsplit(g,s,j)
  print(g,s,r,u,flush=True)
  h,f=sides(g,s,j)
  def tab(t):return [[int(x),int(y),z] for (x,y),z in t.items()]
  values.append(dict(group=g,seed=s,J=j,beta=r,U=u,H=tab(h),F=tab(f)))
 with open('q46ell_sides.json','w')as f:json.dump(values,f,indent=2)
