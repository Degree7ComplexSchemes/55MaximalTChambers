"""Independent check of the excursion certificate (connections through triangulations with unused points).

  python verify_excursions.py tcurve_connections.json tcurve_excursions.json [tcurve_signature_witnesses.json]

An excursion is a chain of states.  A state is a triangulation of the triangle of side 7 whose vertex set is a subset
of the 36 lattice points (triangles of any area), integer heights certifying that it is regular with the unused points
strictly above, and signs at the used points.  The first and the last state are primitive (49 unimodular triangles).
Checked here:
 * every state: the triangles tile the big triangle; the heights are strictly convex across every interior edge and
   every unused point lies strictly above the triangle(s) containing it; the patchwork of the state has 16 components;
 * every step is one of the moves of TWO_CELL_WALL.md:
     22   flip of the diagonal of a strictly convex quadrilateral, circuit rule
     31   removal / insertion of a vertex inside a triangle, circuit rule
     21   removal / insertion of a vertex in the interior of an interior edge pq with opposite vertices a and b:
          circuit rule on the edge, or (two-cell rule) a and b at lattice distance 1 from the edge and no admissible
          signs (s, tau)
     21b  removal / insertion of a vertex on a side of the big triangle: third vertex at lattice distance 1 from the
          side, or circuit rule
     C    sign change at a corner whose star is one unimodular triangle
   circuit rule (exact form): with the primitive affine relation sum m_w w = 0 of the points involved, the step is
   allowed iff there are no signs (sx, sy, lam) with  sigma_w sx^(w_1) sy^(w_2) = lam sign(m_w)  for all w;
 * the twisted set of the first state lies in orbit a and that of the last state in orbit b (orbits as listed in
   tcurve_connections.json); both satisfy the maximality criterion.
Then the classes of tcurve_connections.json (whose own checks are done by verify_connections.py) are merged along the
excursions and counted.  With the witness file: the 47 witnesses lie in pairwise different classes.
Nothing here imports the search code."""
import sys, json, itertools, collections
from math import gcd
D=7
cert=json.load(open(sys.argv[1])); exc=json.load(open(sys.argv[2]))
P=[tuple(p) for p in cert['points']]; IDX={p:i for i,p in enumerate(P)}
assert sorted(P)==sorted((i,j) for i in range(D+1) for j in range(D+1-i))
onb=lambda p:p[0]==0 or p[1]==0 or p[0]+p[1]==D
CORN=((0,0),(D,0),(0,D))
side=lambda a,b:(a[0]==0 and b[0]==0) or (a[1]==0 and b[1]==0) or (a[0]+a[1]==D and b[0]+b[1]==D)
PERMS=[(lambda p,pm=pm:(lambda b:(b[pm[0]],b[pm[1]]))((p[0],p[1],D-p[0]-p[1]))) for pm in itertools.permutations(range(3))]
def canon(T): return min(tuple(sorted(tuple(sorted((f(a),f(b)))) for a,b in T)) for f in PERMS)
orbits=[canon([(tuple(a),tuple(b)) for a,b in T]) for T in cert['orbits']]
def det(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
llen=lambda a,b:gcd(abs(a[0]-b[0]),abs(a[1]-b[1]))
def maximal_criterion(T):
    cnt=collections.Counter()
    for a,b in T:
        ia,ib=not onb(a),not onb(b)
        if ia and ib: return False
        if ia: cnt[a]+=1
        if ib: cnt[b]+=1
    return all(v%2==0 for v in cnt.values())
def inside(t,u):
    a,b,c=t; s=det(a,b,c); d1=det(a,b,u)*s; d2=det(b,c,u)*s; d3=det(c,a,u)*s
    return d1>=0 and d2>=0 and d3>=0
class State:
    def __init__(s,rec):
        s.tris=frozenset(tuple(sorted(tuple(p) for p in t)) for t in rec['triangles']); h=rec['heights']; s.bit=list(rec['signs'])
        assert len(h)==36 and all(isinstance(x,int) for x in h) and len(s.bit)==36 and set(s.bit)<={0,1}
        s.used=set(p for t in s.tris for p in t); assert s.used<=set(P)
        assert all(s.bit[IDX[p]]==0 for p in P if p not in s.used)
        own=collections.defaultdict(list); area=0
        for t in s.tris:
            assert det(*t)!=0; area+=abs(det(*t))
            for a,b in itertools.combinations(t,2): own[(a,b)].append([p for p in t if p!=a and p!=b][0])
        assert area==D*D
        s.E={}; per=0
        for (a,b),v in own.items():
            if len(v)==1: assert side(a,b); per+=llen(a,b)
            else:
                assert len(v)==2 and not side(a,b) and det(a,b,v[0])*det(a,b,v[1])<0; s.E[(a,b)]=tuple(v)
                c,d=v; dd=det(a,b,c); sg=1 if dd>0 else -1
                assert abs(dd)*h[IDX[d]]>sg*(det(d,b,c)*h[IDX[a]]+det(a,d,c)*h[IDX[b]]+det(a,b,d)*h[IDX[c]])
        assert per==3*D          # total area and perimeter right, interior edges shared by two triangles on opposite sides: a tiling
        for u in P:
            if u in s.used: continue
            for t in s.tris:
                if inside(t,u):
                    a,b,c=t; dd=det(a,b,c); sg=1 if dd>0 else -1
                    assert abs(dd)*h[IDX[u]]>sg*(det(u,b,c)*h[IDX[a]]+det(a,u,c)*h[IDX[b]]+det(a,b,u)*h[IDX[c]])
        s.own=own
    def sg(s,p): return -1 if s.bit[IDX[p]] else 1
    def ncomp(s):
        par={}
        def find(x):
            par.setdefault(x,x)
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        def node(e,q):
            a,b=e
            if a[0]==0 and b[0]==0: q=(1,q[1])
            elif a[1]==0 and b[1]==0: q=(q[0],1)
            elif a[0]+a[1]==D and b[0]+b[1]==D: q=max(q,(-q[0],-q[1]))
            return (e,q)
        val=lambda p,q:s.sg(p)*(q[0] if p[0]%2 else 1)*(q[1] if p[1]%2 else 1)
        for t in s.tris:
            for q in ((1,1),(1,-1),(-1,1),(-1,-1)):
                ch=[e for e in itertools.combinations(t,2) if val(e[0],q)!=val(e[1],q)]
                assert len(ch) in (0,2)
                if ch: par[find(node(ch[0],q))]=find(node(ch[1],q))
        return len({find(x) for x in list(par)})
    def twisted(s):
        assert len(s.tris)==D*D and s.used==set(P); T=[]
        for (a,b),(c,d) in s.E.items():
            if (c[0]-d[0])%2==0 and (c[1]-d[1])%2==0: tw=s.bit[IDX[c]]!=s.bit[IDX[d]]
            else: tw=(s.bit[IDX[a]]^s.bit[IDX[b]]^s.bit[IDX[c]]^s.bit[IDX[d]])==0
            if tw: T.append((a,b))
        return T
def circuit_ok(circ,S):
    """circ: list of (point, m); allowed iff no signs (sx,sy,lam) with sigma_w sx^w1 sy^w2 = lam sign(m_w) for all w"""
    assert sum(m for _,m in circ)==0 and sum(m*p[0] for p,m in circ)==0 and sum(m*p[1] for p,m in circ)==0 and all(m!=0 for _,m in circ)
    for sx in (1,-1):
        for sy in (1,-1):
            for lam in (1,-1):
                if all(S.sg(p)*(sx if p[0]%2 else 1)*(sy if p[1]%2 else 1)==(lam if m>0 else -lam) for p,m in circ): return False
    return True
def egcd(a,b):
    if b==0: return (1,0) if a>0 else (-1,0)
    x,y=egcd(b,a%b); return y,x-(a//b)*y
def two_cell_ok(p,u,q,a,b,S):
    """u in the interior of the edge pq, opposite vertices a,b; S carries the signs (including the sign of u)"""
    al=llen(p,u); be=llen(u,q); n=al+be; e=((q[0]-p[0])//n,(q[1]-p[1])//n)
    assert (p[0]+al*e[0],p[1]+al*e[1])==u
    sgs=[s for s in (1,-1) if s**be==-S.sg(u)*S.sg(q) and s**al==-S.sg(p)*S.sg(u)]
    if not sgs: return True
    x,y=egcd(e[0],e[1]); v=(-y,x); assert e[0]*v[1]-e[1]*v[0]==1
    co=lambda w:((w[0]-p[0])*v[1]-(w[1]-p[1])*v[0], e[0]*(w[1]-p[1])-e[1]*(w[0]-p[0]))
    (xa,ha),(xb,hb)=co(a),co(b)
    if ha*hb>=0 or abs(ha)!=1 or abs(hb)!=1: return False
    return not any(S.sg(a)*S.sg(b)*s**((xa+xb)%2)==1 for s in sgs)      # h_a+h_b=2: tau does not matter
def step(S1,S2):
    """returns the kind of the move S1 -> S2 or raises"""
    R=S1.tris-S2.tris; A=S2.tris-S1.tris
    if S1.used==S2.used:
        if not R and not A:
            diff=[p for p in P if S1.bit[IDX[p]]!=S2.bit[IDX[p]]]; assert len(diff)==1 and diff[0] in CORN
            ts=[t for t in S1.tris if diff[0] in t]; assert len(ts)==1 and abs(det(*ts[0]))==1; return 'C'
        assert S1.bit==S2.bit and len(R)==2 and len(A)==2
        t1,t2=R; ab=sorted(set(t1)&set(t2)); assert len(ab)==2; a,b=ab; c=[p for p in t1 if p not in ab][0]; d=[p for p in t2 if p not in ab][0]
        assert A=={tuple(sorted((c,d,a))),tuple(sorted((c,d,b)))} and det(c,d,a)*det(c,d,b)<0 and det(a,b,c)*det(a,b,d)<0
        assert circuit_ok([(a,det(b,c,d)),(b,-det(a,c,d)),(c,det(a,b,d)),(d,-det(a,b,c))],S1); return '22'
    # removal (S1 has one more vertex) or insertion: check as a removal from the state that has the vertex
    if len(S1.used)<len(S2.used): return step(S2,S1)+' (insertion)'
    xs=list(S1.used-S2.used); assert len(xs)==1 and S2.used<S1.used; x=xs[0]; assert x not in CORN
    assert all(S1.bit[IDX[p]]==S2.bit[IDX[p]] for p in P if p!=x) and all(x in t for t in R)
    nb=sorted(set(p for t in R for p in t)-{x})
    if onb(x):
        assert len(R)==2 and len(A)==1; pq=[y for y in nb if side(x,y)]; c=[y for y in nb if y not in pq]; assert len(pq)==2 and len(c)==1
        p,q=pq; c=c[0]; assert det(p,q,x)==0 and (p[0]-x[0])*(q[0]-x[0])+(p[1]-x[1])*(q[1]-x[1])<0
        assert R=={tuple(sorted((p,x,c))),tuple(sorted((x,q,c)))} and A=={tuple(sorted((p,q,c)))}
        al,be=llen(p,x),llen(x,q)
        assert abs(det(p,q,c))==al+be or circuit_ok([(p,be),(q,al),(x,-(al+be))],S1); return '21b'
    if len(R)==3:
        assert len(A)==1 and len(nb)==3; p,q,r=nb
        assert A=={tuple(sorted(nb))} and R=={tuple(sorted((x,p,q))),tuple(sorted((x,q,r))),tuple(sorted((x,p,r)))}
        assert abs(det(x,q,r))+abs(det(p,x,r))+abs(det(p,q,x))==abs(det(p,q,r))
        assert circuit_ok([(p,abs(det(x,q,r))),(q,abs(det(p,x,r))),(r,abs(det(p,q,x))),(x,-abs(det(p,q,r)))],S1); return '31'
    assert len(R)==4 and len(A)==2 and len(nb)==4
    cd=[(c,d) for c,d in itertools.combinations(nb,2) if det(c,d,x)==0 and (c[0]-x[0])*(d[0]-x[0])+(c[1]-x[1])*(d[1]-x[1])<0]
    for c,d in cd:
        a,b=[y for y in nb if y not in (c,d)]
        if A=={tuple(sorted((c,d,a))),tuple(sorted((c,d,b)))} and R=={tuple(sorted((x,c,a))),tuple(sorted((x,d,a))),tuple(sorted((x,c,b))),tuple(sorted((x,d,b)))} and det(c,d,a)*det(c,d,b)<0:
            al,be=llen(c,x),llen(x,d)
            if circuit_ok([(c,be),(d,al),(x,-(al+be))],S1): return '21'
            assert two_cell_ok(c,x,d,a,b,S1); return '21 (two-cell rule)'
    raise AssertionError('not a move')
par=list(range(len(orbits)))
def find(u):
    while par[u]!=u: par[u]=par[par[u]]; u=par[u]
    return u
for c in cert['connections']: par[find(c['a'])]=find(c['b'])
n0=len({find(i) for i in range(len(orbits))}); kinds=collections.Counter(); nst=0
for e in exc['excursions']:
    S=[State(r) for r in e['states']]; nst+=len(S)
    assert all(s.ncomp()==(D-1)*(D-2)//2+1 for s in S)
    t0=S[0].twisted(); t1=S[-1].twisted(); assert maximal_criterion(t0) and maximal_criterion(t1)
    assert canon(t0)==orbits[e['a']] and canon(t1)==orbits[e['b']]
    for s1,s2 in zip(S[:-1],S[1:]): kinds[step(s1,s2)]+=1
    par[find(e['a'])]=find(e['b'])
cls=collections.Counter(find(i) for i in range(len(orbits)))
print('classes of the connection certificate:',n0)
print('excursions checked:',len(exc['excursions']),' states:',nst,' moves:',dict(kinds))
print('classes after merging along the excursions:',len(cls))
print('class sizes:',sorted(cls.values(),reverse=True))
if len(sys.argv)>3:
    oid={o:i for i,o in enumerate(orbits)}; W=json.load(open(sys.argv[3])); W=W['witnesses'] if isinstance(W,dict) else W
    cl=[find(oid[canon([(tuple(a),tuple(b)) for a,b in w['twisted_edges']])]) for w in W]
    print('witnesses:',len(W),' classes containing a witness:',len(set(cl))); assert len(set(cl))==len(W)
