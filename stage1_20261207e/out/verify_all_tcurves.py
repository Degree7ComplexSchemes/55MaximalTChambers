"""Independent check of the connection certificate for all primitive M T-curves of degree 7 that are not reduced
locally: the essential census and the residual family (essential cuts plus images of kappa* = V((4,3),(1,2),(2,5))).

  python verify_all_tcurves.py tcurve_connections_all.json [tcurve_signature_witnesses.json] [--census]

This is verify_connections.py with one change: with --census the list of orbits is compared with the census orbits
together with the residual orbits, both regenerated from scratch (residual twisted set: the symmetric difference of a
family of pairwise non-crossing essential cuts and of a nonempty set of pairwise non-crossing images of kappa* that do
not cross the cuts of the family and have no segment in common with its symmetric difference), and each class after
merging must contain a census orbit.

The certificate lists orbits (under the six coordinate permutations) of twisted sets, triangulations with integer
heights, and connections between orbits.  A connection is a chain of segments.  Checked here:
 * every triangulation is a unimodular triangulation of the triangle of side 7 with all 36 lattice points, and its
   heights are strictly convex across every interior edge (so it is regular);
 * in a segment the triangulation is fixed and signs are flipped one at a time, each flip being one of
       corner with exactly two neighbours / boundary point (not a corner) with exactly three neighbours /
       interior point with exactly four neighbours that is the midpoint of two of them carrying opposite signs
   (Theorem C of STAGE1_PROOF.md);
 * consecutive segments of a chain have the same twisted set at the junction (Theorem B);
 * the first twisted set of a chain lies in orbit a and the last one in orbit b;
 * every state met at the ends of segments satisfies the maximality criterion (Theorem A);
 * orbits that occur in no connection come with a triangulation and a phase having that twisted set.
Then the orbits are merged along the connections and the classes are counted.
With the witness file: the 47 witnesses (pairwise different signatures) lie in pairwise different classes.
With --census: the list of orbits is regenerated from scratch (all families of pairwise non-crossing essential cuts)
and compared; this takes a few minutes.
Nothing here imports the search code."""
import sys, json, itertools, collections
from math import gcd
D=7
args=[a for a in sys.argv[1:] if not a.startswith('--')]
cert=json.load(open(args[0]))
P=[tuple(p) for p in cert['points']]; IDX={p:i for i,p in enumerate(P)}
assert sorted(P)==sorted((i,j) for i in range(D+1) for j in range(D+1-i))
onb=lambda p:p[0]==0 or p[1]==0 or p[0]+p[1]==D
corner=lambda p:p in ((0,0),(D,0),(0,D))
PERMS=[(lambda p,pm=pm:(lambda b:(b[pm[0]],b[pm[1]]))((p[0],p[1],D-p[0]-p[1]))) for pm in itertools.permutations(range(3))]
def canon(T): return min(tuple(sorted(tuple(sorted((f(a),f(b)))) for a,b in T)) for f in PERMS)
orbits=[canon([(tuple(a),tuple(b)) for a,b in T]) for T in cert['orbits']]
assert len(set(orbits))==len(orbits)
def det(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
def maximal_criterion(T):
    cnt=collections.Counter()
    for a,b in T:
        ia,ib=not onb(a),not onb(b)
        if ia and ib: return False
        if ia: cnt[a]+=1
        if ib: cnt[b]+=1
    return all(v%2==0 for v in cnt.values())
class Tri:
    def __init__(s,rec):
        tris=[tuple(sorted(tuple(p) for p in t)) for t in rec['triangles']]; h=rec['heights']
        assert len(tris)==49 and len(set(tris))==49 and len(h)==36 and all(isinstance(x,int) for x in h)
        own=collections.defaultdict(list); nb=collections.defaultdict(set)
        for t in tris:
            assert all(p in IDX for p in t) and abs(det(*t))==1
            for a,b in itertools.combinations(t,2): own[(a,b)].append([p for p in t if p!=a and p!=b][0])
        s.E={}
        for (a,b),v in own.items():
            nb[a].add(b); nb[b].add(a)
            side=(a[0]==0 and b[0]==0) or (a[1]==0 and b[1]==0) or (a[0]+a[1]==D and b[0]+b[1]==D)
            if len(v)==1: assert side
            else:
                assert len(v)==2 and not side and det(a,b,v[0])*det(a,b,v[1])<0
                s.E[(a,b)]=tuple(v); c,d=v; dd=det(a,b,c); m=det(a,d,c)*dd; n=det(a,b,d)*dd; l=1-m-n
                assert (a[0]*l+b[0]*m+c[0]*n,a[1]*l+b[1]*m+c[1]*n)==d
                assert h[IDX[d]]>l*h[IDX[a]]+m*h[IDX[b]]+n*h[IDX[c]]
        # 49 triangles of area 1/2, every side edge once, every other edge twice with the triangles on opposite sides,
        # all 21 side edges present: the triangles tile the big triangle
        assert len(own)-len(s.E)==3*D and set(nb)==set(P)
        s.nb=nb
    def twisted(s,bit):
        T=[]
        for (a,b),(c,d) in s.E.items():
            if (c[0]-d[0])%2==0 and (c[1]-d[1])%2==0: tw=bit[IDX[c]]!=bit[IDX[d]]
            else: tw=(bit[IDX[a]]^bit[IDX[b]]^bit[IDX[c]]^bit[IDX[d]])==0
            if tw: T.append((a,b))
        return T
    def allowed(s,x,bit):
        n=s.nb[x]
        if corner(x): return len(n)==2
        if onb(x): return len(n)==3
        if len(n)!=4: return False
        return any((c[0]+d[0],c[1]+d[1])==(2*x[0],2*x[1]) and bit[IDX[c]]!=bit[IDX[d]] for c in n for d in n)
bits=lambda ph:[(ph>>k)&1 for k in range(36)]
tri=[Tri(r) for r in cert['triangulations']]
print('triangulations checked (unimodular, all 36 points, strictly convex integer heights):',len(tri))
par=list(range(len(orbits)))
def find(u):
    while par[u]!=u: par[u]=par[par[u]]; u=par[u]
    return u
nfl=0; nseg=0; seen=set()
for c in cert['connections']:
    prev=None
    for k,sg in enumerate(c['segments']):
        T=tri[sg['tri']]; bit=bits(sg['start']); tw=T.twisted(bit); assert maximal_criterion(tw)
        if k==0: assert canon(tw)==orbits[c['a']]
        else: assert set(tw)==prev
        for ix in sg['flips']:
            assert T.allowed(P[ix],bit); bit[ix]^=1; nfl+=1
        tw=T.twisted(bit); assert maximal_criterion(tw); prev=set(tw); nseg+=1
    assert canon(prev)==orbits[c['b']]
    par[find(c['a'])]=find(c['b']); seen|={c['a'],c['b']}
for r in cert['isolated']:
    assert canon(tri[r['tri']].twisted(bits(r['phase'])))==orbits[r['orbit']]; seen.add(r['orbit'])
assert seen==set(range(len(orbits)))
cls=collections.Counter(find(i) for i in range(len(orbits)))
print('connections checked:',len(cert['connections']),' segments:',nseg,' sign flips:',nfl,' orbits with their own witness:',len(cert['isolated']))
print('orbits of twisted sets:',len(orbits),' classes after merging:',len(cls))
print('class sizes:',sorted(cls.values(),reverse=True))
if len(args)>1:
    oid={o:i for i,o in enumerate(orbits)}; W=json.load(open(args[1])); W=W['witnesses'] if isinstance(W,dict) else W
    cl=[]
    for w in W:
        T=canon([(tuple(a),tuple(b)) for a,b in w['twisted_edges']]); cl.append(find(oid[T]))
    print('witnesses:',len(W),' classes containing a witness:',len(set(cl)))
    assert len(set(cl))==len(W)
if '--census' in sys.argv:
    BD=[(i,0) for i in range(D+1)]+[(D-j,j) for j in range(1,D+1)]+[(0,j) for j in range(D-1,0,-1)]
    INT=[p for p in P if not onb(p)]
    prim=lambda a,b:gcd(abs(a[0]-b[0]),abs(a[1]-b[1]))==1
    sameside=lambda a,b:(a[0]==0 and b[0]==0) or (a[1]==0 and b[1]==0) or (a[0]+a[1]==D and b[0]+b[1]==D)
    def inside(poly,p):          # integer winding number; p is not on the polygon
        wn=0
        for k in range(len(poly)):
            u,v=poly[k],poly[(k+1)%len(poly)]; cr=det(u,v,p)
            if u[1]<=p[1]:
                if v[1]>p[1] and cr>0: wn+=1
            elif v[1]<=p[1] and cr<0: wn-=1
        return wn!=0
    def small(path):
        i0=BD.index(path[-1]); i1=BD.index(path[0]); n=len(BD)
        poly=list(path)+[BD[(i0+k)%n] for k in range(1,(i1-i0)%n)]
        a=sum(1 for p in INT if p not in path and inside(poly,p)); return min(a,len([p for p in INT if p not in path])-a)
    cuts=[]
    for a,b in itertools.combinations(BD,2):
        if not sameside(a,b) and prim(a,b) and small([a,b])>=4: cuts.append([a,b])
    for w in INT:
        sp=[b for b in BD if prim(b,w)]
        for a,b in itertools.combinations(sp,2):
            if (a[0]-b[0])%2==0 and (a[1]-b[1])%2==0 and small([a,w,b])>=4: cuts.append([a,w,b])
    def crossing(s,t):
        (a,b),(c,d)=s,t
        if s==t: return False
        d1,d2,d3,d4=det(a,b,c),det(a,b,d),det(c,d,a),det(c,d,b)
        if d1*d2<0 and d3*d4<0: return True
        for (p,q,r) in ((a,b,c),(a,b,d),(c,d,a),(c,d,b)):
            if det(p,q,r)==0 and min(p[0],q[0])<=r[0]<=max(p[0],q[0]) and min(p[1],q[1])<=r[1]<=max(p[1],q[1]) and r not in (p,q): return True
        return False
    S=[[tuple(sorted((c[i],c[i+1]))) for i in range(len(c)-1)] for c in cuts]; n=len(cuts)
    comp=[[not any(crossing(s,t) for s in S[i] for t in S[j]) for j in range(n)] for i in range(n)]
    K=[[tuple(sorted((f(x),f(y)))) for x,y in (((4,3),(1,2)),((1,2),(2,5)))] for f in PERMS]
    K=[k for i,k in enumerate(K) if set(k) not in [set(x) for x in K[:i]]]; assert len(K)==6
    kc=[[not any(crossing(s,t) for s in k for t in S[j]) for j in range(n)] for k in K]
    kk=[[not any(crossing(s,t) for s in a for t in b) for b in K] for a in K]
    S=[frozenset(s) for s in S]; KS=[frozenset(k) for k in K]; seenT=set(); seenR=set(); orb=set(); rorb=set(); sys.setrecursionlimit(10000); nf=[0]
    def rec(cand,T,chosen):
        nf[0]+=1
        if T not in seenT:
            seenT.add(T); orb.add(canon(T))
        ok=[k for k in range(len(K)) if all(kc[k][i] for i in chosen) and not (KS[k]&T)]
        for r in range(1,len(ok)+1):
            for Q in itertools.combinations(ok,r):
                if all(kk[a][b] for a,b in itertools.combinations(Q,2)):
                    TT=T
                    for q in Q: TT=TT^KS[q]
                    if TT not in seenR: seenR.add(TT); rorb.add(canon(TT))
        for idx,i in enumerate(cand): rec([j for j in cand[idx+1:] if comp[i][j]],T^S[i],chosen+[i])
    rec(list(range(n)),frozenset(),[])
    print('census regenerated: essential cuts %d, non-crossing families %d, twisted sets %d, orbits %d'%(n,nf[0],len(seenT),len(orb)))
    print('residual family regenerated: twisted sets %d, orbits %d, of which %d are census orbits'%(len(seenR),len(rorb),len(rorb&orb)))
    assert orb|rorb==set(orbits); print('the certificate lists exactly the census orbits and the residual orbits')
    cen=collections.Counter(find(oid) for oid,o in enumerate(orbits) if o in orb)
    assert set(cen)==set(cls); print('every class contains a census orbit; classes:',len(cls))
