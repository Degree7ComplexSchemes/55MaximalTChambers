"""Exact cubic net certificate for the 24854 / 24827 septic comparison.
All comparisons use integer or rational arithmetic. A nonrational coefficient
c=s sqrt(r) in a root expansion is indexed by its signed square s*r.
"""
from q49cwords_odd import *
def extra(r):
 H=dict(zip(P7,r['h']));S=dict(zip(P7,r['ph']))
 D,C,B,A=[{(i,H[i,j]):(-1)**S[i,j] for i in range(8-j) if(i,j)in H}for j in range(4)]
 U,q,A,B=gen(r)
 p=add({k:3*v for k,v in prod(A,C).items()},{k:-v for k,v in prod(B,B).items()})
 F=Counter()
 for (i,k),v in p.items():
  for (j,l),u in q.items():F[i+j-1,k+l]+=v*u*(3*i-2*j)
 return p,q,{k:v for k,v in F.items() if v},U,A

def edgeints(H):
 for a,b in zip(hull(H),hull(H)[1:]):
  t=Q(b[1]-a[1],b[0]-a[0]);f=initial(H,a,b)
  d=math.gcd(*f)
  yield t,tuple(x//d for x in f)

def roots(H,k=(),off=0):
 out=[]
 for t,f in edgeints(H):
  if k and t>=0:continue
  assert f[0] and f[-1]
  F=list(f)
  for x in [-1,1]:
   m=0
   while sum(v*x**i for i,v in enumerate(F))==0:
    F=F[1:]
    for i in range(len(F)-2,-1,-1):F[i]+=F[i+1]*x
    m+=1
   if m==1:out.append(k+((off-t,Q(x)),))
   if m>1:
    assert int(t)==t
    sub=roots(expansion(H,int(t),x),k+((off-t,Q(x)),),off-t)
    assert len(sub)==m
    out+=sub
  if len(F)==2:
   x=Q(-F[0],F[1])
   out.append(k+((off-t,x*abs(x)),))
  elif len(F)==3:
   a,b,c=F
   assert b==0 and a*c<0
   for e in [-1,1]:out.append(k+((off-t,e*Q(-a,c)),))
  else:assert len(F)==1
 return out

def run(s):
 # Frame change on the 24827 end is F(X,Y,Z) -> -F(-X,Y,Z).
 assert s['orbit'] in (24854,24827)
 assert all(v%1024==0 for v in s['h'])
 r=dict(s,h=[v//1024 for v in s['h']])
 d=1 if s['orbit']==24854 else -1
 H=dict(zip(P7,r['h']));S=dict(zip(P7,r['ph']))
 B={(i,H[i,2]):(-1)**S[i,2] for i in range(6)}
 assert d*(-1)**S[4,3]==1
 ops=extra(r)
 allroots={}
 for n,op,N in zip('PQWDA',ops,[10,15,23,22,4]):
  assert min(i for i,k in op)==0 and max(i for i,k in op)==N
  R=roots(op)
  assert len(R)==len(set(R))==N
  allroots[n]=R
 # The W roots include the four A roots. At each leading pair one W matches,
 # since W vanishes identically at every A by the double pole identity.
 for k in allroots['A']:
  assert len(k)==1
  (a,u),=k
  assert abs(u)==1
  assert val(B,-a,u)!=0
  # If W has several roots with this initial pair, resolve A in the
  # translated coordinate up to the first split and match the correct root.
  L=[p for p in allroots['W'] if p[0]==k[0]]
  if len(L)>1:
   assert int(a)==a and int(u)==u
   ka,=roots(expansion(ops[4],-int(a),int(u)),k,a)
   assert len(ka)==2
   allroots['A'][allroots['A'].index(k)]=ka
   L=[p for p in L if p==ka]
  assert len(L)==1
  allroots['W'].remove(L[0])
 # Expand a simple root further if another polynomial has the same
 # leading term. The other variable may first split on a finer scale.
 for n,V in allroots.items():
  for j,k in enumerate(V):
   if len(k)!=1 or not any(len(p)>1 and p[:1]==k for L in allroots.values() for p in L):continue
   (a,u),=k
   assert abs(u)==1 and int(a)==a
   pol=ops['PQWDA'.index(n)]

   shifted=expansion(pol,-int(a),int(u))
   assert any(i==0 for i,k0 in shifted)
   V[j],=roots(shifted,k,a)
 tmp=[(k,v)for v,K in allroots.items()for k in K]
 from functools import cmp_to_key
 def cmp(a,b):
  v=dict(a[0]);u=dict(b[0])
  for h in sorted(set(v)|set(u)):
   if h not in v or h not in u:
    # Every nonterminal coefficient was obtained by translation at +/-1.
    # A missing correction in a shorter prefix is indeterminate.
    assert (h in v or h<max(v))and(h in u or h<max(u)),(a,b)
   if v.get(h,0)!=u.get(h,0):return d*(1 if v.get(h,0)>u.get(h,0) else -1)
  return 0
 tmp.sort(key=cmp_to_key(cmp))
 assert len(tmp)==70 and all(cmp(a,b)==-1 for a,b in zip(tmp,tmp[1:]))
 marks=[k[0]for k,v in tmp if v=='A']
 signs=[1 if d*val(B,-a,u)>0 else -1 for a,u in marks]
 print(s['orbit'],'normalized B signs',signs)
 w=''.join(v for k,v in tmp)
 pos=w.index('AQDP')
 assert w[:pos].count('A')==2
 w=w[pos:]+w[:pos]
 print(s['orbit'],w)
 assert w==words[0 if d==1 else 1]
 return signs
words=["AQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQDWDWDWDWDWDWDWDQWQDWDWDWDWDWDWAWAW","AQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQDWDWDWAWDWDWDQWQDWDWDWDWDWDWDWDWAW"]
from functools import lru_cache
def slots(w):
 out=[]
 z=2
 for i,v in enumerate(w):
  if v=='D':
   assert z in (0,2);z=2-z
  elif v=='A':
   assert z in (0,2);out.append((2-z,'-'if z==0 else '+',i))
  elif v=='P':
   assert z in (0,1)
   out.append((1-z,'+'if z==0 else '-',i))
   out.append((z,'+'if z==1 else '-',i))
   z=1-z
  elif v=='Q':
   assert z in (1,2);out.append((3-z,'-'if z==2 else '+',i))
  elif v=='W':
   assert (w[i-1],w[(i+1)%len(w)]) in ([('Q','Q')] if w[i-1]=='Q'else [(a,b)for a in 'DA' for b in 'DA'])
   if z==0:sg='+'
   elif z==2:sg='-' if w[i-1]!='Q'else'+'
   elif z==1:sg='-'if w[i-1]=='Q'else'+'
   out.append((z,sg,i))
 assert z==2 and len(out)==58
 return out
def match(w):
 z=slots(w)
 @lru_cache(None)
 def M(i,j):
  if j==i:return [()]
  s,d,k=z[i];out=[]
  for h in range(i+1,j,2):
   a,b,m=z[h]
   if s==a and d!=b and m!=k:
    for r in M(i+1,h):
     for t in M(h+1,j):out.append(((k,m),)+r+t)
  return out
 return M(0,len(z))


def record(w,M):
 Z=slots(w)
 edge={}
 # Duplicate incidences at a P are disambiguated by target interval.
 for i,j in M:
  h,=[(k,l)for k,(a,b,id1)in enumerate(Z)if id1==i for l,(c,d,id2)in enumerate(Z) if id2==j and a==c and b!=d]
  k,l=h
  edge[k]=l;edge[l]=k
 assert len(edge)==58
 for i,j in edge.items():
  if i<j:assert not any(not i<edge[k]<j for k in range(i+1,j))
 return [(a,b,edge[k]) for k,(a,b,i) in enumerate(Z)]
def crossing(w,i):
 assert w[i:i+3] in ('DWA','AWD')
 M,=match(w)
 t=w[:i]+w[i:i+3][::-1]+w[i+3:]
 N,=match(t)
 assert record(w,M)==record(t,N)
 print('crossing',i,w[i:i+3],t[i:i+3])
 return t
def central(w):
 M,=match(w)
 Z=slots(w)
 R=record(w,M)
 a=[i for i,(c,d,k)in enumerate(Z)if 48<=k<=54]
 assert len(a)==5
 assert [Z[R[i][2]][2]for i in a]==[23,23,22,21,21]
 assert [Z[i][:2]for i in a]==[(0,'+'),(1,'-'),(2,'+'),(1,'-'),(0,'+')]
 return R
if __name__=='__main__':
 R=[s for s in rows if s['orbit']in (24854,24827)]
 assert sorted((r['orbit'],r['axis'],r['g'])for r in R)==[(24827,1,4),(24854,0,32)]
 assert run(R[0])==run(R[1])==[-1]*4
 for w in words:
  M,=match(w)
  print('unique',M)
 a,b=words
 for i in range(64,53,-2):a=crossing(a,i)
 for i in range(42,48,2):b=crossing(b,i)
 assert a[48:55]=='DWDQWQA' and b[48:55]=='AQWQDWD'
 assert a[:48]+a[55:]==b[:48]+b[55:]
 assert central(a)==central(b)
 print('PASS. Six plus three direct crossings and the common star with the required two more crossings.')
