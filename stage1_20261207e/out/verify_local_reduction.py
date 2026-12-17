"""Independent check of the local reduction certificates (local_reductions.json).

  python3 verify_local_reduction.py local_reductions.json

A cut k is a chord (a primitive segment between two boundary points of Q not on one side) or a V (primitive segments
wa, wb from an interior point w, the apex, to boundary points a = b mod 2).  Its small side R is the closed part of Q
cut off by k that has at most three of the 15 interior points strictly inside.  Checked here, without the search code:

 * coverage: for every cut with a small side except the six images of kappa* = V((4,3),(1,2),(2,5)), and for every set X
   of primitive segments from the apex w to boundary points of R other than a and b (only X = {} for a chord), there is
   a reduction; the small sides of the six images of kappa* have exactly three interior points;
 * the region R, recomputed; R is convex, or it is reflex at w only, in which case R is the union of the triangles
   (w,a,C) and (w,C,b) for a corner C of Q, wC is primitive, and C, b lie on opposite sides of the line wa;
 * each triangulation is a unimodular triangulation of R with all its lattice points (local conditions, boundary, and the
   count of triangles = twice the area); convex R: the integer heights are strictly convex across every interior edge;
   reflex R: wC is an edge, the triangles lie in the two halves and fill them, and each half has strictly convex integer
   heights of its own;
 * each reduction: start with S = the segments of k and X (the twisted segments inside R).  Each move names one of the
   triangulations, which must contain every segment of S; it flips the sign at a point x of R that is not a vertex of k,
   by rule C (x a corner with two neighbours), B (x on the boundary, not a corner, three neighbours) or I (x interior,
   four neighbours, the midpoint of two of them, the other two edges at x in S); it toggles in S exactly the edges whose
   twisting involves the sign at x: those with x as an opposite vertex, and those with x as an end whose two opposite
   vertices differ mod 2 (edges along the sides of Q are never twisted).  The end state has fewer segments than the
   start and is the recorded end."""
import sys, json, itertools, collections
from math import gcd
D=7
P=[(i,j) for i in range(D+1) for j in range(D+1-i)]
CORN={(0,0),(D,0),(0,D)}
onb=lambda p: p[0]==0 or p[1]==0 or p[0]+p[1]==D
def sides(p): return {s for s,c in (('y',p[1]==0),('x',p[0]==0),('z',p[0]+p[1]==D)) if c}
INT=[p for p in P if not onb(p)]
BD=[(i,0) for i in range(D+1)]+[(D-j,j) for j in range(1,D+1)]+[(0,j) for j in range(D-1,0,-1)]
def det(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
prim=lambda a,b: gcd(abs(a[0]-b[0]),abs(a[1]-b[1]))==1
def E(a,b): return (a,b) if a<b else (b,a)
def side_edge(e): a,b=e; return onb(a) and onb(b) and bool(sides(a)&sides(b))
def inside(poly,p):
    wn=0
    for k in range(len(poly)):
        u,v=poly[k],poly[(k+1)%len(poly)]; cr=det(u,v,p)
        if u[1]<=p[1]:
            if v[1]>p[1] and cr>0: wn+=1
        elif v[1]<=p[1] and cr<0: wn-=1
    return wn!=0
def on_seg(u,v,p): return det(u,v,p)==0 and min(u[0],v[0])<=p[0]<=max(u[0],v[0]) and min(u[1],v[1])<=p[1]<=max(u[1],v[1])
def small_side(path):
    n=len(BD); i0=BD.index(path[-1]); i1=BD.index(path[0]); best=None
    for poly in (list(path)+[BD[(i0+k)%n] for k in range(1,(i1-i0)%n)], list(reversed(path))+[BD[(i1+k)%n] for k in range(1,(i0-i1)%n)]):
        ins=[p for p in INT if p not in path and inside(poly,p)]
        if best is None or len(ins)<len(best[1]): best=(poly,ins)
    return best
def all_cuts():
    out=[]
    for a,b in itertools.combinations(BD,2):
        if not (sides(a)&sides(b)) and prim(a,b): out.append((a,b))
    for w in INT:
        sp=[b for b in BD if prim(b,w)]
        for a,b in itertools.combinations(sp,2):
            if (a[0]-b[0])%2==0 and (a[1]-b[1])%2==0: out.append((a,w,b))
    return out
def key(path): return tuple(sorted(E(path[i],path[i+1]) for i in range(len(path)-1)))
PERMS=[(lambda p,pm=pm:(lambda h:(h[pm[0]],h[pm[1]]))((p[0],p[1],D-p[0]-p[1]))) for pm in itertools.permutations(range(3))]
KSTAR={key([f(x) for x in ((4,3),(1,2),(2,5))]):[f(x) for x in ((4,3),(1,2),(2,5))] for f in PERMS}
def area2(poly): return abs(sum(poly[i][0]*poly[(i+1)%len(poly)][1]-poly[(i+1)%len(poly)][0]*poly[i][1] for i in range(len(poly))))
def boundary_edges(poly,R):
    out=set()
    for k in range(len(poly)):
        u,v=poly[k],poly[(k+1)%len(poly)]
        pts=sorted([p for p in R if on_seg(u,v,p)],key=lambda p:(p[0]-u[0])*(v[0]-u[0])+(p[1]-u[1])*(v[1]-u[1]))
        for i in range(len(pts)-1): out.add(E(pts[i],pts[i+1]))
    return out
def tiling(tris,R,poly):
    """tris tile the polygon poly using exactly the lattice points R; returns edge -> list of opposite vertices"""
    Rs=set(R); own=collections.defaultdict(list)
    for t in tris:
        assert len(set(t))==3 and all(p in Rs for p in t) and abs(det(*t))==1, ('triangle',t)
        for a,b in itertools.combinations(t,2): own[E(a,b)].append([p for p in t if p!=a and p!=b][0])
    assert set(p for t in tris for p in t)==Rs and len(set(tris))==len(tris)
    bd=set()
    for e,v in own.items():
        if len(v)==1: bd.add(e)
        else: assert len(v)==2 and det(e[0],e[1],v[0])*det(e[0],e[1],v[1])<0, ('edge',e)
    assert bd==boundary_edges(poly,R), 'boundary of the triangulation'
    assert len(tris)==area2(poly), 'area'
    return own
def strictly_convex(own,h):
    for (a,b),v in own.items():
        if len(v)!=2: continue
        c,d=v; dd=det(a,b,c); m=det(a,d,c)*dd; n=det(a,b,d)*dd; l=1-m-n
        assert (a[0]*l+b[0]*m+c[0]*n,a[1]*l+b[1]*m+c[1]*n)==d
        assert isinstance(h[d],int) and h[d]>l*h[a]+m*h[b]+n*h[c], ('not strictly convex at',(a,b))
def in_tri(T,p): return all(det(T[i],T[(i+1)%3],p)*det(T[i],T[(i+1)%3],T[(i+2)%3])>=0 for i in range(3))
def main(fn):
    data=json.load(open(fn))['cuts']
    small={key(c):(c,small_side(c)) for c in all_cuts() if len(small_side(c)[1])<=3}
    for k,p in KSTAR.items(): assert k in small and len(small[k][1][1])==3
    got={key([tuple(x) for x in g['path']]):g for g in data}
    assert set(got)==set(small)-set(KSTAR), 'coverage of cuts'
    stat=collections.Counter(); nmov=0; nred=0
    for k,g in got.items():
        path=[tuple(x) for x in g['path']]; poly,ins=small[k][1]
        R=sorted(set(path)|{p for p in P if p not in path and (inside(poly,p) or any(on_seg(poly[i],poly[(i+1)%len(poly)],p) for i in range(len(poly))))})
        assert R==sorted(tuple(x) for x in g['region']) and sorted(ins)==sorted(tuple(x) for x in g['small_interior'])
        kv=set(path); n=len(poly); turns=[det(poly[i],poly[(i+1)%n],poly[(i+2)%n]) for i in range(n)]
        convex=all(t>=0 for t in turns) or all(t<=0 for t in turns)
        assert g['kind']==('convex' if convex else 'reflex')
        halves=None
        if not convex:
            a,w,b=path; C=tuple(g['corner']); assert C in CORN and C in R and prim(w,C)
            assert det(w,a,C)*det(w,a,b)<0 and det(w,b,C)*det(w,b,a)<0, 'reflex at w'
            halves=[(w,a,C),(w,C,b)]
            assert area2(poly)==area2(halves[0])+area2(halves[1]) and all(any(in_tri(H,p) for H in halves) for p in R)
            # non-reflex everywhere except w: the turns at the other vertices have the sign of the polygon's orientation
            sgn=1 if sum(poly[i][0]*poly[(i+1)%n][1]-poly[(i+1)%n][0]*poly[i][1] for i in range(n))>0 else -1
            assert all(t*sgn>=0 for i,t in enumerate(turns) if poly[(i+1)%n]!=w)
        TR=[]
        for t in g['triangulations']:
            tris=[tuple(tuple(p) for p in x) for x in t['triangles']]; own=tiling(tris,R,poly)
            if convex:
                strictly_convex(own,{tuple(p):v for p,v in t['heights']})
            else:
                assert E(w,C) in own
                for H,hh in zip(halves,t['heights']):
                    sub=[x for x in tris if all(in_tri(H,p) for p in x)]
                    hp={tuple(p):v for p,v in hh}
                    o2=tiling(sub,sorted(p for p in R if in_tri(H,p)),list(H))
                    strictly_convex(o2,hp)
                assert len(tris)==sum(1 for x in tris if all(in_tri(halves[0],p) for p in x))+sum(1 for x in tris if all(in_tri(halves[1],p) for p in x))
            nb=collections.defaultdict(set)
            for (u,v) in own: nb[u].add(v); nb[v].add(u)
            TR.append((own,nb))
        ks={E(path[i],path[i+1]) for i in range(len(path)-1)}
        if len(path)==3:
            w=path[1]; Y=sorted(E(w,p) for p in R if onb(p) and p not in path and prim(w,p))
        else: Y=[]
        need={frozenset(X) for r in range(len(Y)+1) for X in itertools.combinations(Y,r)}
        have=set()
        for red in g['reductions']:
            X=frozenset(E(tuple(a),tuple(b)) for a,b in red['extra']); assert X<=set(Y) and X not in have; have.add(X)
            S=set(ks)|set(X); n0=len(S)
            for ti,x0,x1,rule in red['moves']:
                own,nb=TR[ti]; x=(x0,x1)
                assert x in R and x not in kv and S<=set(own), ('move',path,x)
                nx=nb[x]
                if x in CORN: assert rule=='C' and len(nx)==2
                elif onb(x): assert rule=='B' and len(nx)==3
                else:
                    assert rule=='I' and len(nx)==4
                    assert any((c[0]+d[0],c[1]+d[1])==(2*x[0],2*x[1]) and all(E(x,o) in S for o in nx if o not in (c,d)) for c,d in itertools.combinations(nx,2)), ('rule I',path,x)
                tog=set()
                for e,v in own.items():
                    if side_edge(e): continue
                    if x in v: tog.add(e)
                    elif x in e:
                        assert len(v)==2
                        if (v[0][0]-v[1][0])%2 or (v[0][1]-v[1][1])%2: tog.add(e)
                S^=tog; nmov+=1
            assert len(S)<n0 and S=={E(tuple(a),tuple(b)) for a,b in red['end']}, ('end',path,sorted(X))
            nred+=1; stat[(g['kind'],'chord' if len(path)==2 else 'V',len(X))]+=1
        assert have==need, ('coverage of extra segments',path)
    print('cuts checked:',len(got),' (chords %d, convex V %d, reflex V %d)'%(sum(1 for g in got.values() if len(g['path'])==2),sum(1 for g in got.values() if len(g['path'])==3 and g['kind']=='convex'),sum(1 for g in got.values() if g['kind']=='reflex')))
    print('reductions checked:',nred,' moves:',nmov)
    byx=collections.Counter()
    for (kd,c,x),v in stat.items(): byx[x]+=v
    print('reductions by number of extra segments:',dict(sorted(byx.items())))
    print('cuts with a small side:',len(small),'; without certificate: the',len(KSTAR),'images of kappa*, each with 3 interior points on its small side')
if __name__=='__main__': main(sys.argv[1])
