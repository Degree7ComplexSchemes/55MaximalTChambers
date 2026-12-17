from q46ell_scan import *

core=[(1,1),(1,2),(2,1)]
def sg(c):return (c>0)-(c<0)
def arg(c):return int(c<0)*2
def solve(d,k,V):return (Q(det(V,k),det(d,k)),Q(det(d,V),det(d,k)))
def reprk(e,n):
 d=sub(e[1],e[0])
 k=next((i,j)for b in range(8)for i in range(-b,b+1)for j in range(-b,b+1)if dot(n,(i,j))==1)
 assert abs(det(d,k))==1
 return d,k
def primitive(y):
 return tuple(int(u/min([abs(z)for z in y if z]))for u in y) if not all(y) else mul(y,Q(1,__import__('math').gcd(*map(int,y))))
def vertex(H,F,q,x):
 V=leading(F,x)
 if len(V)==1:return V[0],sg(F[V[0]][1])
 assert len(V)==2,(x,V)
 for i,j in combinations(q[x],2):
  if sub(j,i)!=sub(V[1],V[0]):continue
  assert H[i][1]*F[V[1]][1]==H[j][1]*F[V[0]][1]
  k,=set(q[x])-{i,j}
  return add(sub(V[0],i),k),sg(-H[k][1]*F[V[0]][1]*H[i][1])
 assert False,(x,V)
def compat(H,q,x,y,e,hemi=1):
 n=primitive(sub(y,x));d,k=reprk(e,n)
 c=-Q(H[e[0]][1],H[e[1]][1])
 a,b,h=q[x]
 u,v=sub(b,a),sub(h,a)
 pars=[solve(d,k,w)for w in (u,v)]
 for phase in (1,-1):
  sr=[]
  for w,(j,l) in zip((b,h),pars):
   r=(arg(H[w][1]*H[a][1])+arg(c)*j+l*phase)%4
   sr.append(r)
  if (sr[0]-hemi)%4 not in (0,1) if hemi==1 else (sr[0]+1)%4 not in (0,3):continue
  if (sr[1]+hemi)%4 not in (0,3) if hemi==1 else (sr[1]-1)%4 not in (0,1):continue
  st=(sr[0]*hemi%4,-(-sr[1]*hemi%4))
  A,B=st[0]*hemi-arg(H[b][1]*H[a][1]),st[1]*hemi-arg(H[h][1]*H[a][1])
  du=det(u,v);w=(Q(A*v[1]-B*u[1],du),Q(B*u[0]-A*v[0],du))
  assert dot(k,w)%4==phase%4
  return phase,w,st
 assert False,(x,y,e,hemi)
def edges(H,F,q,marked,x,y,e):
 n=primitive(sub(y,x));d,k=reprk(e,n)
 c=-Q(H[e[0]][1],H[e[1]][1])
 spans=list(sweep(F,x,y))
 for j,(p,r,V) in enumerate(spans):
  if j:
   prev=spans[j-1][2]
   assert len(prev)+len(V)<=3
   assert set(leading(F,p))==set(prev)|set(V)
 def C(u):return c**solve(d,k,u)[0]
 def series(rows,p):
  dct={}
  for l,h,z in rows:
   if not z:continue
   h+=l*p
   if l not in dct or h>dct[l][0]:dct[l]=(h,z)
   elif h==dct[l][0]:dct[l]=(h,dct[l][1]+z)
  return dct
 def swing(D,t,s):
  best=max(h+l*t for l,(h,a)in D.items())
  eq=[l for l,(h,a)in D.items()if h+l*t==best]
  assert all(D[l][1] for l in eq)
  return max(eq)if s>0 else min(eq)
 out=[]
 def addterm(z):
  if not out or out[-1]!=z:out.append(z)
 for p,r,V in spans:
  if len(V)==1:
   addterm((dot(n,V[0]),sg(C(V[0])*F[V[0]][1])))
   continue
  assert sub(*V)==sub(*e)
  T=V[0]
  assert F[T][1]*H[e[1]][1]==F[V[1]][1]*H[e[0]][1]
  M,=[w for w in marked if not det(sub(p,r),sub(w[3:5],r)) and dot(sub(w[3:5],r),sub(w[3:5],p))<=0]
  o=Q(dot(sub(M[3:5],p),n),dot(n,n))
  t=Q(dot(sub(r,p),n),dot(n,n))
  assert 0<o<t
  rows=[]
  for pol,base,minus in ((H,e[0],-1),(F,T,1)):
   for v,(h,z)in pol.items():
    w=sub(v,base);l=dot(n,w)
    if not l:continue
    rows.append((l,h-pol[base][0]+dot(w,p),minus*C(w)*Q(z,pol[base][1])))
  D=series(rows,0)
  Z=Q(M[0]*M[2])**k[0]*Q(M[1]*M[2])**k[1]*Q(2)**dot(k,M[5:])
  mu=max(h+l*o for l,(h,z)in D.items())
  cc=-sum(z*Z**l for l,(h,z)in D.items()if h+l*o==mu)
  assert cc
  D[0]=(mu,cc)
  # Check no ties of the same slope, hidden zero or larger jump is involved
  # in the upper envelope computed after the binomial cancellation.
  raw=rows+[(0,mu,cc)]
  r0=Q(0)
  while r0<=t:
   top=max(h+l*r0 for l,h,c0 in raw)
   active=[l for l,h,c0 in raw if h+l*r0==top]
   assert len(active)==len(set(active)) and max(active)-min(active)<=1
   l=max(active)
   r0=min([t+1]+[r0+Q(top-(h+j*r0),j-l)for j,h,c0 in raw if j>l])
  s=Q(0)
  while s<t:
   l=swing(D,s,1)
   h,z=D[l];addterm((dot(n,T)+l,sg(z*F[T][1]*C(T))))
   u=min([t]+[Q(h-g,j-l)for j,(g,c0)in D.items()if j>l])
   assert u>s
   s=u
 return out
def branch(H,F,q,marked,X,verbose=False):
 faces=[p for p,t in q.items()if X in t]
 sx=min(faces);Y=[sx]
 while len(Y)<len(faces):
  Y.append(next(v for v in faces if v not in Y and len(set(q[v])&set(q[Y[-1]]))==2))
 hems={sx:1};steps={};nedge=0
 for x,y in zip(Y,Y[1:]+Y[:1]):
  e=tuple(sorted(set(q[x])&set(q[y])))
  a=compat(H,q,x,y,e,hems[x])
  # Need same physical angle for both coordinate charts.
  comps=[(h,U)for h in [1,-1] for U in [compat(H,q,y,x,e,h)]if all((v-w)%4==0 for v,w in zip(U[1],a[1]))]
  assert len(comps)==1
  h,b=comps[0]
  assert hems.setdefault(y,h)==h
  steps[x,y]=a;steps[y,x]=b
  word=edges(H,F,q,marked,x,y,e)
  phase=a[0];delta=0
  for (j,u),(k,v)in zip(word,word[1:]):
   assert k==j+1
   d=(phase*(k-j)+arg(u*v)+2)%4-2
   assert d!=-2,(x,y,word)
   delta+=d
  for p,z,(l,c) in ((x,a,word[0]),(y,b,word[-1])):
   v,s=vertex(H,F,q,p)
   assert dot(primitive(sub(y,x)),v)==l
   assert (dot(v,z[1])+arg(s)-l*phase-arg(c))%4==0,(p,z,word,v,s)
  nedge+=delta
  if verbose:print('edge',e,a[0],word,delta)
 nvert=0
 for i,x in enumerate(Y):
  v,s=vertex(H,F,q,x)
  dx=dot(v,sub(steps[x,Y[(i+1)%len(Y)]][1],steps[x,Y[i-1]][1]))
  nvert+=dx
  if verbose:print('vertex',q[x],v,dx)
 assert (nvert+nedge)%4==0
 return int((nvert+nedge)/4)
def sample(g,idx,seed=0):
 ps,b,J,cs,pi,F=trial(g,seed)
 marked=list(map(m,ps[1:]+[J[idx][1]]))
 H=co(marked);q=triangles(H)
 assert len(q)==16 and all(c for h,c in H.values())
 return H,F,q,marked
if __name__=='__main__':
 from q46top_bridge_check import check
 tests=[(1650,0,24,25,30,0),(808,0,89,91,96,0),(32,0,29,33,40,0),
        (8,4,109,110,115,0),(8,6,109,114,123,0),
        (4,0,29,40,46,5),(1,1,49,54,55,0)]
 if not __debug__:raise RuntimeError('assertions required')
 results=[]
 for g,seed,i,idx,k,s in tests:
  C=check(g,seed,i,idx,k,s)
  H,F,q,marked=sample(g,idx,seed)
  assert C['coefficients']==[[u,v,h,c]for (u,v),(h,c)in H.items()]
  periods=[branch(H,F,q,marked,X)for X in core]
  assert any(v%7 for v in periods)
  print(g,seed,periods,flush=True)
  results.append(dict(group=g,seed=seed,orbit=C['orbit'],J=idx,periods=periods))
 with open('q46ell_periods.json','w')as f:json.dump(results,f,indent=2)
