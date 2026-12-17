"""Exact check of 51 distinct projective M-septic chambers. Python 3.10+.
The input is the original 58-class table. No orientation or isotopy labels needed.
"""
from collections import Counter,defaultdict
from itertools import combinations,permutations,product
from functools import cmp_to_key
from pathlib import Path
from random import Random
import json
if not __debug__: raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent
P=[(i,j) for i in range(8) for j in range(8-i)]
def sg(x):return (x>0)-(x<0)
def neg(p):return tuple(-t for t in p)
def sub(a,b):return tuple(i-j for i,j in zip(a,b))
def cr(a,b):return a[0]*b[1]-a[1]*b[0]
def edge(a,b):return tuple(sorted((a,b)))
def components(edges):
    out={}
    for a in sorted(edges):
        if a in out:continue
        q=[a];out[a]=a
        for v in q:
            for w in sorted(edges[v]):
                if w not in out:q.append(w);out[w]=a
    return out
def boundary(p):return 0 in p or sum(p)==7
BD=[(i,0) for i in range(8)]+[(7-j,j) for j in range(1,8)]+[(0,j) for j in range(6,0,-1)]
def check_cut(path):
    a,b=BD.index(path[0]),BD.index(path[-1])
    poly=path+[BD[(b+j)%21] for j in range(1,(a-b)%21)]
    count=[0,0]
    for p in P:
        if boundary(p) or p in path:continue
        k=0
        for u,v in zip(poly,poly[1:]+poly[:1]):
            if (u[1]>p[1])!=(v[1]>p[1]) and cr(sub(v,u),sub(p,u))*(v[1]-u[1])>0:k+=1
        count[k%2]+=1
    return min(count)>=4
def is_essential(tw):
    # Noncrossing is automatic for a subset of triangulation edges.
    # Enumerate all essential cuts carried by those edges and take their F2 span.
    basis={frozenset()}
    vertices=sorted(set().union(*tw)) if tw else []
    bd=[v for v in vertices if boundary(v)]
    for a,b in combinations(bd,2):
        for w in [None]+[p for p in vertices if not boundary(p)]:
            if w and any(t%2 for t in sub(a,b)):continue
            path=[a,w,b] if w else [a,b]
            segs=frozenset(edge(i,j) for i,j in zip(path,path[1:]))
            if segs<=tw and check_cut(path):basis|={t^segs for t in basis}
    return frozenset(tw) in basis
def chart(r):
    H=dict(zip(P,r['heights'],strict=True))
    s=dict(zip(P,r['phase'],strict=True))
    tr=[tuple(sorted(map(tuple,t))) for t in r['triangles']]
    assert len(set(tr))==len(tr)==49 and all(set(t)<=set(P) for t in tr)
    assert set(s.values())<={0,1}
    assert all(isinstance(v,int) and v>=0 for v in H.values())
    dual=defaultdict(list)
    for a,b,c in tr:
        v,w=sub(b,a),sub(c,a)
        d=cr(v,w);assert abs(d)==1
        u=((H[b]-H[a])*w[1]-(H[c]-H[a])*v[1])*d
        z=(v[0]*(H[c]-H[a])-w[0]*(H[b]-H[a]))*d
        assert all(H[p]>=H[a]+u*(p[0]-a[0])+z*(p[1]-a[1])+63 for p in P if p not in (a,b,c))
        for i,j,k in ((a,b,c),(a,c,b),(b,c,a)):dual[i,j].append((k,(u,z)))
    tw=set()
    for (a,b),sides in dual.items():
        if len(sides)==1:continue
        (c,_),(d,_)=sides
        same=all(t%2==0 for t in sub(c,d))
        if (s[c]!=s[d] if same else (s[a]+s[b]+s[c]+s[d])%2==0):tw.add((a,b))
    def canon(edges):
        return min(sorted(edge(*[tuple((*p,7-sum(p))[i] for i in perm) for p in e]) for e in edges) for perm in permutations(range(3)))
    assert canon(tw)==canon(r['twisted_edges'])
    assert is_essential(tw),r['orbit_index']
    regions=defaultdict(set);walls=defaultdict(set);colors={}
    for t in tr:
        for eps in product((1,-1),repeat=3):
            v=[]
            for p in t:
                x,y,z=(a*b for a,b in zip(eps,(*p,7-sum(p))))
                a=(x,y,z);v.append(a)
                col=(-1)**((s[p]+sum(u for u in a if u<0))%2)
                assert colors.setdefault(a,int(col))==col
                regions[a]
            crossing=[]
            for a,b in combinations(v,2):
                if colors[a]==colors[b]:regions[a].add(b);regions[b].add(a)
                else:crossing.append(edge(a,b))
            if crossing:
                e,f=crossing;walls[e].add(f);walls[f].add(e)
    reg=components(regions);cir=components(walls)
    assert len(set(cir.values()))==31 and len(set(reg.values()))==32
    assert all(len(v)==2 for v in walls.values())
    adj=defaultdict(set);contacts=defaultdict(list);bounds={}
    for e,l in sorted(cir.items()):
        a,b=e;u,v=edge(reg[a],reg[b]);assert u!=v and bounds.setdefault(l,(u,v))==(u,v)
        adj[u].add(l);adj[v].add(l)
        i,j=edge(tuple(map(abs,a[:2])),tuple(map(abs,b[:2])))
        if len(dual[i,j])==2:
            (_,c),(_,d)=dual[i,j]
            signs=tuple(sg(e+f) for e,f in zip(a,b))
            assert all(signs)
            contacts[l].append((signs,i,j,c,d))
    J,=[l for l in bounds if l==cir[edge(*map(neg,l))]]
    base,=[v for v in bounds[J] if colors[v]==1]
    def inside(l,r):
        a,b=bounds[l];assert r in (a,b)
        return b if a==r else a
    top=sorted(adj[base]-{J})
    nest=[l for l in top if len(adj[inside(l,base)])>1]
    if nest:
        B,=nest
        inn=sorted(adj[inside(B,base)]-{B})
        ids=inn+sorted(set(top)-{B})+[B,J]
    else:inn=[];ids=top+[J]
    assert len(ids)==len(set(ids))==16
    assert len(set(ids)|{cir[edge(*map(neg,l))] for l in ids})==31
    assert all(contacts[l] for l in ids)
    return ids,len(inn),contacts,tw

def draw(ids,contacts,rng):
    m=[]
    for l in ids:
        signs,a,b,c,d=rng.choice(contacts[l]); r=rng.randrange(1,1013)
        u,v=[t*r+s*(1013-r) for t,s in zip(c,d)]
        h=rng.randrange(-5,6)
        m.append((*signs,u,v,h*(b[1]-a[1]),h*(a[0]-b[0])))
    return m
def maximizing_face(weights):
    """Integer Hungarian dual; a permutation of tight entries attains the maximum."""
    n = len(weights)
    u, v, matching = [[0]*(n+1) for _ in range(3)]
    for row in range(1, n+1):
        matching[0] = row
        used = {0}
        j = 0
        minimum, parent = [None]*(n+1), [0]*(n+1)
        while True:
            i = matching[j]
            for k in range(1, n+1):
                if k in used:
                    continue
                cost = -weights[i-1][k-1] - u[i] - v[k]
                if minimum[k] is None or cost < minimum[k]:
                    minimum[k], parent[k] = cost, j
            delta, k = min((minimum[k], k) for k in range(1,n+1) if k not in used)
            for l in range(n+1):
                if l in used:
                    u[matching[l]] += delta
                    v[l] -= delta
                elif minimum[l] is not None:
                    minimum[l] -= delta
            j = k
            if matching[j] == 0:
                break
            used.add(j)
        while j:
            matching[j] = matching[parent[j]]
            j = parent[j]
    gaps = [[-x-u[i+1]-v[j+1] for j,x in enumerate(r)] for i,r in enumerate(weights)]
    assert all(x>=0 for r in gaps for x in r)
    assert sorted(matching[1:])==list(range(1,n+1))
    assert all(gaps[matching[j]-1][j-1]==0 for j in range(1,n+1))
    return gaps


def determinant(matrix):
    m = [r[:] for r in matrix]
    sign, previous = 1, 1
    for k in range(len(m)-1):
        i = next((i for i in range(k,len(m)) if m[i][k]), None)
        if i is None:
            return 0
        if i != k:
            m[i], m[k] = m[k], m[i]
            sign = -sign
        for i in range(k+1,len(m)):
            for j in range(k+1,len(m)):
                value = m[k][k]*m[i][j]-m[i][k]*m[k][j]
                assert value%previous == 0
                m[i][j] = value//previous
        previous = m[k][k]
    return sign*m[-1][-1]



def lead(m,d):
    basis=[(1,0),(0,1),(0,0)] if d==1 else [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)] if d==2 else [(a,b) for a in range(5) for b in range(5-a)]
    assert len(m)==len(basis)
    gaps=maximizing_face([[a*p[3]+b*p[4] for a,b in basis] for p in m])
    M=[]
    for (x,y,z,_,_,h,k),gap in zip(m,gaps):
        M.append([0 if g else x**a*y**b*z**(d-a-b)*(1<<(a*h+b*k+d*(abs(h)+abs(k)))) for g,(a,b) in zip(gap,basis)])
    return sg(determinant(M))
def signs_for_marks(m,ix,d):
    return lead([m[i] for i in ix],d)
def cofactor(ids,contacts,rng):
    co=[0]*16;w=[None]*16
    for attempt in range(100):
        m=draw(ids,contacts,rng)
        for i in range(16):
            if co[i]:continue
            co[i]=(-1)**i*lead(m[:i]+m[i+1:],4)
            if co[i]:w[i]=m
        if all(co):return [x*co[-1] for x in co],w
    raise ValueError(co)

def nested(row,ids,k,contacts,rng):
    co,w=cofactor(ids,contacts,rng)
    for attempt in range(200):
        m=draw(ids,contacts,rng)
        triples={t:signs_for_marks(m,t,1) for t in combinations(range(14),3) if min(t)<k}
        if not all(triples.values()):continue
        def D(*t):
            return triples[tuple(sorted(t))]*(-1)**sum(i>j for i,j in combinations(t,2))
        keys=[]
        for root in range(k):
            rest=[i for i in range(14) if i!=root]
            f=rest.pop()
            def cmp(a,b):
                return 0 if a==b else -D(root,a,b)*D(root,f,a)*D(root,f,b)
            rest.sort(key=cmp_to_key(cmp))
            assert all(cmp(i,j)<0 for i,j in combinations(rest,2))
            rest.append(f)
            for L in (rest,rest[::-1]):
                for j in range(13):
                    order=[root]+L[j:]+L[:j]
                    colors=tuple((i<k,co[i]) for i in order)
                    base=D(*order[:3])
                    block=tuple(base*D(*t) for t in combinations(order,3) if min(t)<k)
                    keys.append((colors,block))
        result=dict(inner=k,cofactor=co,marks=m,quartic_samples=w,component_ids=ids)
        if k==1 and co.count(-1)==6 and co[:1]+co[-2:]==[1]*3:
            six=[i for i in range(1,14) if co[i]<0]
            six.sort(key=lambda j:sum(D(0,j,l)<0 for l in range(1,14) if co[l]<0 and l!=j))
            if all(D(0,i,j)>0 for i,j in combinations(six,2)):
                W=signs_for_marks(m,six,2)
                if not W:continue
                if W>0:
                    six.reverse()
                    eps=-1
                else:eps=1
                Q=[signs_for_marks(m,[0]+six[:i]+six[i+1:],2) for i in range(6)]
                L=signs_for_marks(m,six[1::2],1)*eps
                if not L or not all(Q):continue
                assert signs_for_marks(m,six,2)==-1
                assert all(D(0,i,j)*eps==1 for i,j in combinations(six,2))
                result.update(indices=six,common_sheet_multiplier=eps,W=-1,Q=Q,alternating_triple=L)
                result['test']=all(q==1 for q in Q) and L<0
        return (k,co[-2],min(keys),result.get('test')),result
    raise ValueError(row['orbit_index'])
def unnested(r,ids,contacts,rng):
    # A sufficiently small displacement into each disk preserves all strict tests.
    for trial in range(100):
        m=draw(ids,contacts,rng)
        lines={t:signs_for_marks(m,t,1) for t in combinations(range(15),3)}
        if not all(lines.values()):continue
        quads=[t for t in combinations(range(15),4) if abs(sum((-1)**i*lines[t[:i]+t[i+1:]] for i in range(4)))==4]
        stat=Counter(a for t in quads for a in t)
        if len(quads)!=100:
            return (0,len(quads)),dict(marks=m,cyclic_quartets=len(quads))
        orders=[]
        for t in quads:
            rest=[i for i in range(15) if i not in t]
            sign={(i,j):signs_for_marks(m,(*t,i,j),2) for i,j in combinations(rest,2)}
            if not all(sign.values()):break
            def D(i,j):return sign[i,j] if i<j else -sign[j,i]
            a=rest.pop()
            def cmp(i,j):
                return -D(i,j)*D(a,i)*D(a,j) if i!=j else 0
            rest.sort(key=cmp_to_key(cmp))
            assert all(cmp(i,j)<0 for i,j in combinations(rest,2))
            order=[a]+rest
            word=[stat[j] for j in order]
            assert Counter(word)=={20:8,25:3}
            orders.append((t,order,sum(word[j]!=word[j-1] for j in range(11))==2))
        if len(orders)==100:
            b=sum(t[-1] for t in orders)
            return (0,len(quads),b),dict(marks=m,cyclic_quartets=len(quads),adjacencies=b,orders=orders)
    raise ValueError(r['orbit_index'])
def run(seed=36514,save=True):
    rows=json.loads((HERE/'input/tcurve_class_representatives.json').read_text())['classes']
    g=defaultdict(list);out=[];old=set()
    for r in rows:
        ids,k,contacts,tw=chart(r)
        j=r['orbit_index'];rng=Random(seed+j)
        if k:
            key,w=nested(r,ids,k,contacts,rng)
            old.add(key[:-1])
        else:
            key,w=unnested(r,ids,contacts,rng)
            print('unnested',j,key)
        g[key].append(j)
        if j in (18158,18113):
            print('six-oval test',j,w['W'],w['Q'],w['alternating_triple'])
            assert w['W']==-1 and w['Q']==[1]*6 and w['test']==(j==18113)
        out.append(dict(orbit=j,key=key,**w))
    print('Unrefined nested keys',len(old))
    print('Distinct keys',len(g),'from',len(rows),'representatives')
    print('Unresolved sets', [v for v in g.values() if len(v)>1])
    assert len(old)==46 and len(g)==51 and len(rows)==58
    if save:
        reps=[]
        for orbits in g.values():
            r,=[r for r in rows if r['orbit_index']==orbits[0]]
            M=max(r['heights'])
            coeffs=[(-1)**s*(1<<(M-h)) for h,s in zip(r['heights'],r['phase'])]
            assert all(z!=0 and abs(z).bit_count()==1 for z in coeffs)
            reps.append(dict(orbit=orbits[0],max_height=M,coefficients_hex=[hex(z) for z in coeffs]))
        (HERE/'septic_51_integer_vectors.json').write_text(json.dumps(dict(exponents=[(x,y,7-x-y) for x,y in P],representatives=reps),separators=(',',':'))+'\n')
        (HERE/'dec13_lower51.json').write_text(json.dumps(dict(seed=seed,classes=list(g.values()),records=out),separators=(',',':'))+'\n')
    return list(g.values())
if __name__=='__main__':run()
