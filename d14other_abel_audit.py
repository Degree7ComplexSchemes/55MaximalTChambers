"""Independent exact audit using only the four exported annulus charts.
No calls to the main Abel implementation. The elliptic-curve argument is
mathematical and is not proved by testing endpoints.
"""
import itertools, json, collections, math
from fractions import Fraction as R
from pathlib import Path
from itertools import combinations, product
HERE=Path(__file__).resolve().parent
D=json.loads((HERE/'d14graph_annulus_input.json').read_text())
V=range(13)
def sg(x):return (x>0)-(x<0)
def parse(p):
 x,y,z,u,v,a,b=map(R,p)
 assert all(w*w==1 for w in (x,y,z)) and a.denominator==b.denominator==1
 return (int(x),int(y),int(z),u,v,int(a),int(b))
def initial(P,d):
 mon=[(i,j)for i in range(d+1)for j in range(d+1-i)]
 if d==2:mon=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
 if d==1:mon=[(1,0),(0,1),(0,0)]
 n=len(P);assert len(mon)==n
 ws=[];rs=[]
 for x,y,z,u,v,a,b in P:
  assert 1009%u.denominator==1009%v.denominator==0
  ws.append([i*int(1009*u)+j*int(1009*v)for i,j in mon])
  B=[i*a+j*b for i,j in mon]
  rs.append([x**i*y**j*z**(d-i-j)*(1<<(w-min(B)))for (i,j),w in zip(mon,B)])
 # Integer Hungarian dual. Verify feasibility, complementary slackness
 # and the full signed sum of the maximizing terms by elimination.
 A=[0]*(n+1);B=[0]*(n+1);p=[0]*(n+1)
 for i in range(1,n+1):
  p[0]=i;u=0;c=[math.inf]*(n+1);prev=[None]*(n+1);seen=set()
  while p[u]:
   seen.add(u);r=p[u]
   for j in range(1,n+1):
    if j in seen:continue
    new=-ws[r-1][j-1]-A[r]-B[j]
    if new<c[j]:prev[j]=u;c[j]=new
   h,u=min((c[j],j)for j in range(1,n+1)if j not in seen)
   for j in range(n+1):
    if j in seen:A[p[j]]+=h;B[j]-=h
    else:c[j]-=h
  while u:
   p[u]=p[prev[u]];u=prev[u]
 gaps=[[-ws[i][j]-A[i+1]-B[j+1]for j in range(n)]for i in range(n)]
 assert min(map(min,gaps))>=0 and sorted(p[1:])==list(range(1,n+1))
 assert all(gaps[p[j]-1][j-1]==0 for j in range(1,n+1))
 M=[[0 if h else t for t,h in zip(row,gr)]for row,gr in zip(rs,gaps)]
 sign=1
 for j in range(n):
  i=next(i for i in range(j,n)if M[i][j])
  if i!=j:M[i],M[j]=M[j],M[i];sign*=-1
  pivot=M[j][j];sign*=sg(pivot)
  for i in range(j+1,n):
   f=M[i][j]
   M[i]=[a*abs(pivot)-b*f*sg(pivot)for a,b in zip(M[i],M[j])]
 return sign

def components(graph):
 ans={}
 for a in graph:
  if a in ans:continue
  todo=[a];ans[a]=a
  for t in todo:
   for b in graph[t]:
    if b not in ans:ans[b]=a;todo.append(b)
 return ans
def chart(row):
 dom=tuple((i,j)for i in range(8)for j in range(8-i))
 H=dict(zip(dom,row['heights'],strict=True));P=dict(zip(dom,row['phase'],strict=True))
 G=collections.defaultdict(set);C=collections.defaultdict(set)
 def link(graph,a,b):graph[a].add(b);graph[b].add(a)
 def edge(p,q):return tuple(sorted((p,q)))
 def flip(v):return tuple(-t for t in v)
 def reflect(e):return edge(*map(flip,e))
 tri=set();signs={}
 for t in row['triangles']:
  a,b,c=map(tuple,t);tri.add(tuple(sorted((a,b,c))))
  i,j=b[0]-a[0],b[1]-a[1];k,l=c[0]-a[0],c[1]-a[1];m=i*l-j*k
  assert abs(m)==1
  u=m*(l*(H[b]-H[a])-j*(H[c]-H[a]));v=m*(i*(H[c]-H[a])-k*(H[b]-H[a]))
  assert all(H[z]-H[a]>(z[0]-a[0])*u+(z[1]-a[1])*v for z in dom if z not in (a,b,c))
  for x,y,z in product([-1,1],repeat=3):
   points=[]
   for i,j in (a,b,c):
    p=(x*i,y*j,z*(7-i-j));points.append(p);G[p]
    s=(-1)**P[i,j]*x**i*y**j*z**(7-i-j);assert signs.setdefault(p,s)==s
   crossed=[]
   for p,q in combinations(points,2):
    if signs[p]!=signs[q]:crossed.append(edge(p,q))
    else:link(G,p,q)
   if crossed:link(C,*crossed)
 assert len(tri)==49 and all(len(neigh)==2 for neigh in C.values())
 regs=components(G);cir=components(C);circles=set(cir.values())
 assert len(circles)==31 and len(set(regs.values()))==32
 adj=collections.defaultdict(set);sides=collections.defaultdict(set)
 for e,r in cir.items():
  for p in e:adj[regs[p]].add(r);sides[r].add(regs[p])
 J,=[r for r in circles if cir[reflect(r)]==r]
 sheet,=[v for v in sides[J] if signs[v]>0]
 outer=set();I=B=None
 for c in adj[sheet]-{J}:
  other,=sides[c]-{sheet}
  if len(adj[other])==1:outer.add(c)
  else:
   assert I is None
   I,=adj[other]-{c};B=c
 assert len(outer)==13 and I
 order={J:0};prev=J;now=next(iter(C[J]))
 while now!=J:
  order[now]=len(order);nxt,=C[now]-{prev};prev,now=now,nxt
 def locate(p):
  x,y,z,u,v,h,k=p
  wt={q:H[q]-u*q[0]-v*q[1] for q in dom}
  a,b=[q for q,w in wt.items()if w==min(wt.values())]
  assert (a[0]-b[0])*h+(a[1]-b[1])*k==0
  e=edge(*[(x*i,y*j,z*(7-i-j))for i,j in (a,b)])
  return cir[e],order.get(e)
 return locate,outer,I,B,J

def frame(pts):
 f={(i,j):initial([pts[0],pts[i+1],pts[j+1]],1)for i,j in combinations(V,2)}
 f.update({(j,i):-v for (i,j),v in list(f.items())})
 return f
def polar(A,f):
 a=A[0];s={i:(1 if i==a else f[a,i])for i in A}
 o=sorted(A,key=lambda i:sum(s[i]*s[j]*f[i,j]<0 for j in A if j!=i))
 assert all(s[i]*s[j]*f[i,j]==1 for i,j in combinations(o,2))
 return o,s
def levels(P,F,A):
 o,s=polar(A,F)
 raw={}
 K=range(9)
 for t in combinations(K,3):
  pts=[P[1+o[i]] for i in t]
  val=initial(pts,1)*math.prod(s[o[i]]for i in t)
  # Walk lexicographic monotone paths from the first triple
  if t==(0,1,2):raw[t]=(val,0);continue
  runs=[]
  for q,k in enumerate(t):
   if k and k-1 not in t:
    w=t[:q]+(k-1,)+t[q+1:];v,j=raw[w];runs.append(j+int(v!=val))
  assert len(set(runs))==1
  raw[t]=(val,runs[0])
 parts={}
 for t1 in combinations(K,3):
  if t1[0]!=0:continue
  rest=sorted(set(K)-set(t1))
  for t2 in combinations(rest,3):
   if t2[0]!=rest[0]:continue
   t3=tuple(sorted(set(rest)-set(t2)));u=(t1,t2,t3)
   parts[u]=sum(raw[k][1]for k in u)
 assert len(parts)==280
 low=min(parts.values());high=max(parts.values());bound=list(range(high,low+3))
 assert bound
 return dict(angular_order=o,linear_signs=''.join('+' if t>0 else '-'for t,v in raw.values()),
  minimum=[low,min(parts,key=parts.get)],maximum=[high,max(parts,key=parts.get)],
  bound=bound,residues=[k%3 for k in bound])

def pair(D):
 f={(i,j):v for i,j,v in D['frame']}
 curves=D['curves']
 P=[[parse(p)for p in c['points']]for c in curves]
 assert all(frame(pts)==f for pts in P)
 order,_=polar(tuple(V),f);maps=[]
 for e,k in product([1,-1],V):
  t={i:order[(k+e*j)%13]for j,i in enumerate(order)}
  if len({f[t[i],t[j]]*s for (i,j),s in f.items()})==1:maps.append([t[i]for i in V])
 assert sorted(maps)[0]==list(V)
 out=dict(groups=D['groups'],maps=maps,endpoints=[])
 if len(maps)==2:
  m=maps[1];assert f[0,2]==f[2,5]==f[5,0]==1
  five=(0,1,2,4,5)
  signs=[initial([p[0]]+[p[t[j]+1]for j in five],2)for t,p in zip(maps,P)]
  assert signs==[-1,1]
  out.update(rejected_five=five,rejected_signs=signs)
 else:assert len(maps)==1
 for c,pts in zip(curves,P):
  locate,outer,I,B,J=chart(c['seed'])
  assert locate(pts[0])[0]==I and {locate(p)[0]for p in pts[1:]}==outer
  omitted=(5,10,11,12) if c['group']in (902,40)else(8,10,11,12)
  A=tuple(i for i in V if i not in omitted)
  cycle=next(t for t in itertools.permutations(A,3)if all(f[i,j]==1 for i,j in zip(t,t[1:]+t[:1])))
  sample=next(s for s in c['samples']if tuple(s['A'])==A)
  assert sample['external']is None
  R=[pts[i+1]for i in A]
  b=parse(sample['B']);jp=[parse(p)for p in sample['J']]
  assert locate(b)[0]==B and all(locate(j)[0]==J for j in jp)
  ranks=[locate(j)[1] for j in jp]
  assert len(set(ranks))==6
  js=[initial([j]+R,3)for _,j in sorted(zip(ranks,jp))]
  assert all(x==-y for x,y in zip(js,js[1:]+js[:1]))
  x,z=[initial([p]+R,3)for p in [pts[0],b]]
  assert x==-z
  out['endpoints'].append(dict(group=c['group'],orbit=c['seed']['orbit_index'],A=A,cycle=cycle,
   x=x,B=z,J=js,**levels(pts,f,A)))
 a,b=out['endpoints']
 assert not set(a['residues']).intersection(b['residues'])
 return out
report=[pair(d)for d in D['pairs']]
(HERE/'d14other_abel_audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(report)
