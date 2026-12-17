"""Primitive quartic chart check."""
from q46top_bridge import *
from q46ell_edges import co,triangles
from collections import defaultdict,Counter
def classify(H):
    if any(not b for a,b in H.values()):return '?'
    q=triangles(H)
    if len(q)!=16 or any(len(f)!=3 for f in q.values()):return '?'
    G=defaultdict(set)
    for tri in q.values():
        for sx,sy,sz in product((1,-1),repeat=3):
            signs={}
            for a,b in tri:
                c=4-a-b
                signs[sx*a,sy*b,sz*c]=sg(H[a,b][1])*sx**a*sy**b*sz**c
            for u in signs:
                G[u].update(v for v in signs if signs[u]==signs[v])
    comp={}
    for root in sorted(G):
        if root in comp:continue
        stack=[root]
        while stack:
            u=stack.pop()
            if u not in comp:comp[u]=root; stack.extend(G[u])
    comps=set(comp.values())
    if len(comps)!=5:return 'other'+str(len(comps))
    main,=[v for v in comps if comp[tuple(-x for x in v)]==v]
    def sig(u):return sg(H[abs(u[0]),abs(u[1])][1])*sg(u[0] or 1)**abs(u[0])*sg(u[1] or 1)**abs(u[1])*sg(u[2] or 1)**abs(u[2])
    return 'hyper' if len({sig(u) for u in comps if u!=main})==2 else 'disjoint'
def run(g,pos,seed=0):
    ps,b,J,cs,l=setup(g)
    if seed:ps=marks(l,cs,Random(seed))
    S=list(map(integral,ps[1:]))
    print(g,seed,[(i,classify(co(S+[integral(J[i][1])])))for i in range(pos-10,pos+11)],flush=True)
if __name__=='__main__':
    for g,j in zip([1650,808,32,8,4,1],[20,90,25,110,35,50]):run(g,j)
