from collections import Counter
if not __debug__:raise RuntimeError("Enable assertions.")
from fractions import Fraction as Q
import itertools,json
P7=[(i,j)for i in range(8)for j in range(8-i)]
def det(a,b,c):return (a[0]-c[0])*(b[1]-c[1])-(a[1]-c[1])*(b[0]-c[0])
def add(A,B):
 V=Counter(A);V.update(B)
 return {p:c for p,c in V.items()if c}
def prod(*Ps):
 V={(0,0):1}
 for F in Ps:
  Z=Counter()
  for (i,x),a in V.items():
   for (j,y),b in F.items():Z[i+j,x+y]+=a*b
  V={p:c for p,c in Z.items()if c}
 return V
def hull(V):
 z=[];low={}
 for i,h in V:low[i]=min(h,low.get(i,h))
 for i,j in sorted(low.items()):
  while len(z)>1 and det(z[-2],z[-1],(i,j))<=0:z.pop()
  z.append((i,j))
 return z
def initial(V,a,b):
 return [V.get((i,a[1]+Q((b[1]-a[1])*(i-a[0]),b[0]-a[0])),0)for i in range(a[0],b[0]+1)]
def Cdisc(H,S):
 D,C,B,A=[{(i,H[i,j]):(-1)**S[i,j] for i in range(8-j) if(i,j)in H}for j in range(4)]
 def merge(*terms):
  U={}
  for k,*t in terms:U=add(U,{p:k*c for p,c in prod(*t).items()})
  return U
 v=merge((1,B,B,C,C),(-4,A,C,C,C),(-4,B,B,B,D),(-27,A,A,D,D),(18,A,B,C,D))
 q=merge((27,A,A,D),(-9,A,B,C),(2,B,B,B))
 return v,q,A,B

def gen(r):
 H=dict(zip(P7,r['h']));S=dict(zip(P7,r['ph']))
 return Cdisc(H,S)
def edges(V):
 Z=hull(V)
 for a,b in zip(Z,Z[1:]):
  f=initial(V,a,b)
  d=math.gcd(*f); yield Q(b[1]-a[1],b[0]-a[0]),tuple(x//d for x in f)
import math
rows=json.load(open('q49cubic_odd.json'))

def val(V,t,x):
 t=int(t) if t.denominator==1 else t
 t0,t1=t.numerator,t.denominator
 h=min(k*t1-t0*i for i,k in V)
 return sum(v*x**i for (i,k),v in V.items()if k*t1-t0*i==h)
def root(f):
 return Q(-f[0],f[1])if len(f)==2 else Q(-f[1],2*f[2])


def expansion(V,t,c):
 G=Counter()
 for (i,k),u in V.items():
  for j in range(i+1):G[j,k-t*i]+=u*math.comb(i,j)*int(c)**(i-j)
 return {p:v for p,v in G.items()if v}
fails=Counter()
def drw(r):
 D,q,A,B=gen(r)
 ev=[];marks={}
 for t,f in edges(A):
  c=root(f);z=val(D,t,c);b=val(B,t,c)
  assert b and len(f)==2
  l=min(k-t*i for i,k in A);lead=sum(i*w*c**(i-1) for (i,k),w in A.items() if k-t*i==l)
  assert lead
  if z:ev.append((t,c,('a'if z<0 else 'A')if b*lead>0 else('b'if z<0 else 'B')))
  else:
   qmark='a'if b*lead>0 else 'b'
   assert int(t)==t and c==1
   U=expansion(A,int(t),1)
   l,= [l for l,F in edges(U)if l<0]
   marks[t,c]=(t,c,l,qmark)
 for t,f in edges(D):
  c=root(f);u=val(q,t,c);v=val(A,t,c)
  if not v:
   mark=marks.pop((t,c))
   assert u and len(f)==3 and mark[:2]==(t,c)
   U=expansion(D,int(t),1)
   assert min(k for (j,k)in U if j==2)==min(k for (j,k)in U)
   (l,F),=[(l,F)for l,F in edges({p:x for p,x in U.items()if p[0]<=2})if l<0]
   assert l>mark[2] and F==(-4,0,1),(F,l,mark)
   A1=expansion(A,int(t),1)
   ev.append((t,c,('H'if u*val(A1,l,-2)>0 else 'L')+mark[3]+('H'if u*val(A1,l,2)>0 else 'L')))
   continue
  assert u or len(f)==3
  sym='H'if u*v>0 else 'L'
  if len(f)==2:ev.append((t,c,sym));continue
  assert len(f)==3 and f[0]==f[2]==1 and abs(f[1])==2
  assert int(t)==t
  t=int(t)
  ev.append((t,c,rec(D,q,t,c,v,0)))
 ev.sort(key=lambda z:(z[1]>0,-z[0]if z[1]<0 else z[0],z[1]))
 assert len(set((t,c)for t,c,m in ev))==len(ev) and not marks
 assert min(i for i,k in D)==0 and max(i for i,k in D)==22
 N=min((k,v)for (i,k),v in D.items()if i==22)[1]
 assert N
 return ('+'if N>0 else '-')+''.join(m for t,c,m in ev)
def rec(D,q,t,c,v,level):
 H=expansion(D,t,c);T=expansion(q,t,c)
 assert min(k for (j,k) in H if j==2)==min(k for (j,k) in H)
 st=[(l,F) for l,F in edges({p:x for p,x in H.items()if p[0]<=2}) if l<0]
 if len(st)==2:
  out=[]
  for l,F in st:
   assert len(F)==2
   c=root(F)
   m=val(T,l,c)*v
   assert m
   out.append((c>0,-l if c<0 else l,'H'if m>0 else 'L'))
  return ''.join(x[2]for x in sorted(out))
 assert len(st)==1 and len(st[0][1])==3,st
 l,F=st[0];disc=F[1]**2-4*F[0]*F[2]
 if disc<0:return ''
 if disc==0:
  c1=root(F);assert c1.denominator==1
  assert int(l)==l
  return rec(H,T,int(l),int(c1),v,level+1)
 assert math.isqrt(disc)**2==disc,(r['orbit'],F)
 a,b=sorted([Q(-F[1]+s*math.isqrt(disc),2*F[2]) for s in (-1,1)])
 m=val(T,l,a)*v;n=val(T,l,b)*v
 assert m*n,(r['orbit'],t,c,l,F,m,n)
 return ('H'if m>0 else 'L')+('H'if n>0 else 'L')

def trace(w):
 
 S=w[1:];d={};V=[-1,-2,-3]if w[0]=='+'else[-1]
 def root(a):
  if a not in d:d[a]=a
  while a!=d[a]:a=d[a]
  return a
 def join(a,b):d[root(a)]=root(b)
 for j,k in enumerate(S):
  if k in 'AaBb':
   assert len(V)==(3 if k.isupper() else 1)
   t=V.pop(-1 if k.upper()=='A' else 0)
   join(t,j)
   V.insert(0 if k.upper()=='A' else len(V),t)
  else:
   l=0 if k=='L'else 1
   if len(V)==3:
    join(j,V[l]);join(j,V[l+1]);del V[l:l+2]
   else:assert len(V)==1;V[l:l]=[j,j]
 assert len(V)==(3 if w[0]=='+' else 1)
 for j,p in enumerate(V):join(p,j-len(V))
 labels=[root(j)for j in range(len(S))]
 blocks=[root(i)for i in V]
 assert sum(k%2 for k in Counter(blocks).values())==1
 pts=[labels[i]for i,k in enumerate(S)if k not in 'LH']
 odd=root(V[0]) if len(V)==1 else (root(V[1])if root(V[0])==root(V[2]) else root(V[0])if root(V[1])==root(V[2]) else root(V[2]))
 assert odd==next(k for k,v in Counter(blocks).items()if v%2)
 return odd,len(set(labels)),[pts.index(j)for j in pts],{j:[(i,k)for i,k in enumerate(S) if labels[i]==j]for j in set(labels)}


def transpose(w):
 return w.translate(str.maketrans('LHAaBb','HLBbAa'))
def canon(w):
 q=w[1:]
 return min(y for i in range(len(q))for x in [q[i:]+transpose(q[:i])] for y in [x,transpose(x),x[::-1].translate(str.maketrans('ABab','BAba')),transpose(x[::-1].translate(str.maketrans('ABab','BAba')))])
if __name__=='__main__':
 D={};table=['group,orbit,axis,word']
 for r in rows:
  w=drw(r)
  odd,m,pat,g=trace(w)
  assert m==10 and pat==[0]*4 and any(c not in 'HL'for i,c in g[odd]),(r['orbit'],w,m,pat,g)
  D.setdefault((r['g'],canon(w)),[]).append((r['orbit'],r['axis'],w))
  table.append(','.join([str(r['g']),str(r['orbit']),str(r['axis']),w]))
 for (u,v),t in D.items():print(u,v,len(t),t[0])
 assert len(D)==len(set(v for u,v in D))==19
 from pathlib import Path
 path=Path('q49cwords_odd.csv')
 output='\n'.join(table)+'\n'
 if path.exists():assert path.read_text()==output
 else:path.write_text(output)
