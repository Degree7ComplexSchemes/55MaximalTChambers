"""Rebuild the two rational maps as germs. Check the combinatorics
including all connections of the split star, in a second implementation.
The coefficient proof uses only standard-library integer/rational arithmetic.
"""
from q50net import *
rows=json.load(open("q51p_endpoints.json"))
def ext(r):
 H={(i,j):t for (i,j),t in zip(P7,r['h']) if 2*i+5*j<=20 and j<=3}
 S=dict(zip(P7,r['ph']))
 D,C,B,A=[{(i,H[i,j]):(-1)**S[i,j] for i in range(8-j) if(i,j)in H}for j in range(4)]
 U,q,A,B=Cdisc(H,S)
 p=add({k:3*v for k,v in prod(A,C).items()},{k:-v for k,v in prod(B,B).items()})
 F=Counter()
 for (i,k),v in p.items():
  for (j,l),u in q.items():F[i+j-1,k+l]+=v*u*(3*i-2*j)
 return p,q,{k:v for k,v in F.items() if v},U,A,B
def run(r):
 ops=ext(r)
 allroots={}
 for n,op,N in zip('PQWDA',ops,[10,15,20,22,2]):
  assert min(i for i,k in op)==0 and max(i for i,k in op)==N,(n,min(i for i,k in op),max(i for i,k in op))
  R=roots(op)
  assert len(R)==len(set(R))==N
  allroots[n]=R
 B=ops[-1];d=1
 # W vanishes at every A by the double pole identity.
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
 assert len(tmp)==67 and all(cmp(a,b)==-1 for a,b in zip(tmp,tmp[1:]))
 marks=[k[0]for k,v in tmp if v=='A']
 signs=[1 if d*val(B,-a,u)>0 else -1 for a,u in marks]

 w=''.join(v for k,v in tmp)
 return signs,w

from q51a_audit import expected
import q51p_faces as face
from functools import lru_cache

def slots(w):
 out=[]
 z=2
 for i,v in enumerate(w):
  if v=='D':
   assert z in (0,2);z=2-z
  elif v=='A':
   assert z in (0,2);out.append((2-z,'-'if z==0 else '+',i))
  elif v=='T':
   for b in [2-z,z,2-z]:out.append((b,'+'if b==0 else '-',i))
  elif v=='P':
   assert z in (0,1)
   out.append((1-z,'+'if z==0 else '-',i))
   out.append((z,'+'if z==1 else '-',i))
   z=1-z
  elif v=='Q':
   assert z in (1,2);out.append((3-z,'-'if z==2 else '+',i))
  elif v=='W':
   assert (w[i-1],w[(i+1)%len(w)]) in ([('Q','Q')] if w[i-1]=='Q'else [(a,b)for a in 'DAT' for b in 'DAT'])
   if z==0:sg='+'
   elif z==2:sg='-' if w[i-1]!='Q'else'+'
   elif z==1:sg='-'if w[i-1]=='Q'else'+'
   out.append((z,sg,i))
 assert z==2 and len(out)==(56 if len(w)==66 else 58)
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
     for t in M(h+1,j):out.append(((i,h),)+r+t)
  return out
 return M(0,len(z))



def end(n):
 r,=[s for s in rows if s["orbit"]==n]
 sig,w=run(r)
 assert w==expected[n] and sig==[1,1]
 assert r["ph"][P7.index((5,2))]==r["ph"][P7.index((2,3))]==1
 disc=ext(r)[3]
 assert min((j,c)for (i,j),c in disc.items()if i==22)[1]>0
 w+='T'
 m=w.index("A");w=w[m:]+w[:m]
 assert w[22]=='A'and w.index('T')>22
 z=slots(w)
 M,=match(w)
 assert tuple(sorted(M))==tuple(sorted(face.PAIRS)) and w==face.WORDS[int(n==24855)]
 mate={u:v for i,j in M for u,v in ((i,j),(j,i))}
 assert len(mate)==58
 print(n,w)
 print("Chords",[(z[i][2],z[j][2])for i,j in M])
 k=w.rindex('QWQ')
 c=[i for i,(_,_,j)in enumerate(z) if k<=j<=k+2]
 assert len(c)==3 and [z[mate[i]][2]for i in c]==[23,22,21]
 assert [z[i][:2] for i in c]==[(1,'-'),(2,'+'),(1,'-')]
 # Preserve the three remote endpoints of the star. Label the fourth by
 # the slot on the boundary that replaces Q h Q.
 r=w[:k]+'W'+w[k+3:]
 Z=slots(r)
 keep=[i for i in range(58)if i not in (c[0],c[2])]
 assert len(keep)==len(Z)==56
 assert [Z[keep.index(c[1])][2],Z[keep.index(c[1])][:2]]==[k,(2,'-')]
 assert all(z[i][:2]==Z[l][:2] for l,i in enumerate(keep)if i!=c[1])
 star=[keep.index(mate[j])for j in c]+[keep.index(c[1])]
 pairs=sorted((keep.index(i),keep.index(j))for i,j in M if i not in c and j not in c)
 assert len(pairs)==26
 assert all((all(i<b<j for b in star) or all(not i<b<j for b in star))for i,j in pairs)
 return r,tuple(star),tuple(pairs)

def verify_all():
 w,star,M=end(24855)
 g,F,N=end(23570)
 assert (star,M)==(F,N)
 assert w.index('T')==64 and g.index('T')==36
 assert w[:36]==g[:36]
 print('Four star slots',star)
 z=slots(w)
 for j in range(14,-1,-1):
  p=36+2*j
  assert face.typed(w)==face.split_state(j)
  assert w.index('T')==p and w[37::2]=='W'*15
  v=slots(w)
  assert [a[:2]for a in z]==[a[:2]for a in v]
  assert [v[t][2]for t in star[:3]]==[23,22,21]
  assert len({v[t][2] for t in star})==4
  assert all(v[i][2]!=v[k][2]for i,k in M)
  # Each of the 26 ordinary chords must have strict interval endpoints.
  # Some chords join two W's. They connect opposing high extrema with
  # an edge order making the leftward pole crossings possible.
  for i,k in M:
   assert v[i][0]==v[k][0]and v[i][1]!=v[k][1]
   if w[v[i][2]]==w[v[k][2]]=='W':
    assert v[i][:2]==(2,'+') and v[k][:2]==(2,'-') and v[i][2]in(8,16,28)
  # The intervening W value may move towards infinity even if attached to another W.
  ref={u:t for i,k in M for u,t in ((i,k),(k,i))}
  assert all(i in star or w[v[ref[i]][2]] in 'PQW' for i,(_,_,t)in enumerate(v) if t>=36 and w[t]=='W')
  h=v[star[3]][2]
  loc='W' if w[h]=='W' else 'T'+str(sum(t==h for _,_,t in v[:star[3]]))
  print('T at',p,'star at',h,loc)
  if j:
   assert w[p-2:p+1]=='DWT'
   w=w[:p-2]+'TWD'+w[p+1:]
 assert w==g
 print('PASS both orders, all 14 crossings, all inside and outside attachments')
if __name__=='__main__':verify_all()
