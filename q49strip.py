"""A rational net certificate for the 4 to 808 comparison.
Run with Python 3.11+, assertions enabled, from the directory containing input/.
All valuations are at the positive patchwork germ.
"""
import json,itertools,collections
if not __debug__:raise RuntimeError("Assertions must be enabled.")
T=json.load(open('input/tcurve_connections.json'))
group={}
adj=collections.defaultdict(set)
for e in T['connections']+json.load(open('input/tcurve_excursions.json'))['excursions']:
 a,b=e['a'],e['b'];adj[a].add(b);adj[b].add(a)
for v in json.load(open('input/tcurve_class_representatives.json'))['classes']:
 if v['signature_witness_id']!='tc:46':continue
 i=v['orbit_index'];group[i]=v['orbits_in_class']
 u=[i]
 for j in u:
  for q in adj[j]:
   if q not in group:group[q]=group[i];u.append(q)
 assert len(u)==group[i]

# Twist routines from replay_representatives.py.
def canonical_twists(edges):
    return min(tuple(sorted(tuple(sorted(tuple((x, y, 7-x-y)[k] for k in perm[:2])
                                        for x, y in edge)) for edge in edges))
               for perm in itertools.permutations(range(3)))


def actual_twists(triangles, phases):
    opposite = {}
    for triangle in triangles:
        for a, b in itertools.combinations(sorted(triangle), 2):
            opposite.setdefault((a, b), []).append(next(p for p in triangle if p not in (a, b)))
    for (a, b), points in opposite.items():
        if len(points) == 2:
            c, d = points
            same_class = all((x-y) % 2 == 0 for x, y in zip(c, d))
            if (phases[c] != phases[d] if same_class else
                    sum(phases[p] for p in (a, b, c, d)) % 2 == 0):
                yield a, b
import json
from itertools import combinations
P7=[(i,j)for i in range(8)for j in range(8-i)]
def encode(edges,perm=(0,1,2)):
 def f(z):return tuple((z[0],z[1],7-sum(z))[i]for i in perm[:2])
 return frozenset(tuple(sorted(map(f,v)))for v in edges)
def check_atlas():
 assert group[24903]==4 and group[21819]==808
 for n in (24903,21819):
  b,h,z=lift(n)
  assert encode(actual_twists(z,b))==encode(T["orbits"][n])
  assert all(abs(area(*t))==1 for t in z)and len(z)==20
  assert all(b[i,1]==0 for i in range(7)) and all(b[i,3]==i%2 for i in range(5))
  for j in [1,3]:
   for i in range(7-j):
    t,=[t for t in z if {(i,j),(i+1,j)}<=set(t)]
    a,=[k for k in t if k[1]!=j]
    assert a[1]==2 and b[a]==((1+a[0])%2 if j==1 else 0)
  print(n,"strip vertices",[(a,h[a],(-1)**b[a])for a in sorted(h)])
  print(n,"strip twists",sorted(actual_twists(z,b)))
def fetch(n):
 r=next(t for t in T['connections'] if n in [t['a'],t['b']])
 end=n==r['b']
 seg=r['segments'][-1 if end else 0]
 rec=T['triangulations'][seg['tri']]
 bits=seg['start']
 if end:
  for x in seg['flips']:bits^=1<<x
 a=dict(zip(P7,[(bits>>x)&1 for x in range(36)]))
 tri=[tuple(map(tuple,t))for t in rec['triangles']]
 edges=list(actual_twists(tri,a))
 assert canonical_twists(edges)==canonical_twists(T['orbits'][n])
 perm=next(p for p in itertools.permutations(range(3)) if encode(edges,p)==encode(T['orbits'][n]))
 def f(t):return tuple((t[0],t[1],7-sum(t))[i]for i in perm[:2])
 b={f(z):v for z,v in a.items()}
 # Normalize region at bottom or top to Harnack
 return b,[tuple(map(f,k))for k in tri]
def area(a,b,c):return (a[0]-c[0])*(b[1]-c[1])-(a[1]-c[1])*(b[0]-c[0])
def sub(n):
 b,t=fetch(n)
 z=[tuple(sorted(q))for q in t if all(1<=i[1]<=3 for i in q)]
 p=sorted(k for k in P7 if k[1]in (1,2,3))
 ed=collections.Counter(q for k in z for q in itertools.combinations(k,2))
 m=[(k,i)for k,i in ed.items()if i==1 and k[0][1]!=k[1][1]]
 for v in p:
  ee=[k[1]if k[0]==v else k[0] for k,i in m if v in k]
  if len(ee)==2 and ee[0][1]==ee[1][1] and abs(area(v,*ee))==1:
   a=tuple(sorted([v]+ee))
   if a not in z:z.append(a)
 assert len(z)==20,(n,m,len(z))
 return p,b,sorted(z)
def lift(n):
 p,b,z=sub(n)
 H={24903:[294,174,66,186,72,42,90,0,24,0,0,12,30,12,6,66,54,114],21819:[126,96,72,90,42,6,60,0,30,36,0,60,18,12,114,6,54,0]}[n]
 h={x:v//6 for x,v in zip(p,H)}
 def gap(t,v):
  a,b,c=t
  return h[v]-area(*t)*(h[a]*area(v,b,c)+h[b]*area(a,v,c)+h[c]*area(a,b,v))
 assert all(gap(t,v)>0 for t in z for v in p if v not in t)
 return b,h,z

def deriv(b,h):
 def mult(a,c,flag=0):
  u=collections.Counter()
  for (i,j),v in a.items():
   for (k,l),w in c.items():u[i+k,j+l]+=v*w*((i-2*k)if flag else 1)
  return {p:v for p,v in u.items()if v}
 F=[{(i,h[i,j]):(-1)**b[i,j]for i in range(8-j)}for j in [1,2,3]]
 P=mult(F[0],F[2])
 R=mult(P,F[1],1)
 return F,P,{(i-1,j):v for (i,j),v in R.items()}
def hull(w):
 z=[]
 for i in sorted(set(i for i,h in w)):
  j=min(h for x,h in w if x==i)
  while len(z)>1 and area(z[-2],z[-1],(i,j))<=0:z.pop()
  z.append((i,j))
 return z
from fractions import Fraction as Q

def event(n):
 b,h,z=lift(n);F,P,R=deriv(b,h)
 events=[]
 for H,y,N in zip(F+[R],["C","B","A","r"],[6,5,4,13]):
  Z=hull(H)
  assert Z[0][0]==0 and Z[-1][0]==N
  for (a,b),(c,d)in zip(Z,Z[1:]):
   t=Q(b-d,c-a)
   start,end=H[a,b],H[c,d]
   if c-a==1:events.append((t,Q(-start,end),y))
   else:
    assert c-a==2 and end==-start and not H.get((a+1,b-t),0)
    for x in (1,-1):events.append((t,Q(x),y))
 assert len(set((t,x)for t,x,y in events))==len(events)==28
 def val(F,t,x):
  V=[(i,h+i*t,c)for (i,h),c in F.items()]
  m=min(v for i,v,c in V)
  return m,sum(c*x**i for i,v,c in V if v==m)
 out=[]; signs=[]
 for t,x,y in sorted(events,key=lambda v:(v[1]>0,-v[0]if v[1]>0 else v[0],v[1])):
  p,v=val(P,t,x);q,w=val(F[1],t,x)
  typ=y
  if y=='r':
   assert v and w and p!=2*q
   typ='n' if v<0 else ('h' if p-2*q<0 else 'l')
   print(n,'critical',str(t),str(x),typ,'4AC/B^2',str(4*v/w**2),'exponent',p-2*q)
  if y=='B':
   assert v
   typ='D' if v<0 else 'U'
  if y in 'CA':
   assert (x<0 and w<0)if y=='C' else (x>0 and w>0)
  out.append(typ)
 rot=next(i for i,c in enumerate(out)if c=='C')
 return ''.join(out[rot:]+out[:rot])
A=["CnClCDnDClCnCUlhAnAlAnAUlhlU","CnClCnClCnCUlhADnDAlAnAUlhlU"]
def graph(a):
 v=[]
 for i,x in enumerate(a):
  if x=='n':v.append(('x'if a[i-1]=='D'else'X',i))
  if x=='U':v.append(('x',i))
  if x=='D':v.append(('Y',i))
  if x=='h':v.append(('y',i))
  if x=='l':v.append(('z'if a[i-1]in'hU' else 'Z',i))
 def chord(v):
  if not v:yield [];return
  for j in range(1,len(v),2):
   if v[0][0]!=v[j][0].swapcase():continue
   for b in chord(v[1:j]):
    for c in chord(v[j+1:]):yield [(v[0][1],v[j][1])]+b+c

 S=list(chord(v));assert len(S)==1
 return sorted(S[0])
def surgery(a,M):
 old=[i for i,c in enumerate(a)if c!='D']
 new={i:j for j,i in enumerate(old)}
 star=[];match=[]
 for i,j in M:
  if any(a[t]=='D'or a[t]=='n'and a[t-1]=='D' for t in (i,j)):
   star.extend(new[t]for t in (i,j) if t in new)
  else:match.append((new[i],new[j]))
 assert len(star)==4 and {a[old[i]] for i in star}=={'n','h'}
 return a.replace('D',''),sorted(star),sorted(match)
if __name__=='__main__':
 check_atlas()
 Z=[]
 for i,n in enumerate((24903,21819)):
  a=event(n)
  assert a==A[i]
  # All 10 preimages of 1 are on real monotone segments
  vals={'n':-1,'l':-1,'h':1,'C':-1,'A':-1,'U':1,'D':-1}
  assert sum(vals[z]!=vals[a[j-1]] for j,z in enumerate(a))==10
  M=graph(a);data=surgery(a,M);Z.append(data)
  print(n,a,M,data)
 assert Z[0]==Z[1]
 print("PASS common net after moving the two negative double poles.")
