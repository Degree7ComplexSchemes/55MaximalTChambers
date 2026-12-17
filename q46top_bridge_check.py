"""Exact replay of the strict hyperbolic bridges. Run in the audit directory.
This uses the boundary chart and Laurent conventions of q46pencil.py.
"""
import json
from pathlib import Path
from q46top_hyp import *
from d14graph_check import arcs
from itertools import combinations

if not __debug__:raise RuntimeError("Assertions required.")
TABLE=[
(1650,0,24,25,30,0),(808,0,89,91,96,0),(32,0,29,33,40,0),
(8,2,109,114,120,0),(8,4,109,110,115,0),(8,6,109,114,123,0),(4,0,29,40,46,5),(1,1,49,54,55,0)]
def check(g,seed,i,j,k,s):
    ps,b,J,cs,l=setup(g)
    if seed:ps=marks(l,cs,Random(seed))
    # Locate actual edges in the signed source triangulation.
    r=next(row for row in json.load(open('input/tcurve_class_representatives.json'))['classes']
           if row['signature_witness_id']=='tc:46' and row['orbits_in_class']==g)
    ids,loc=arcs(r)
    assert l[0]==ids[0] and set(l[1:])==set(ids[2:-1]) and len(ps)==14
    for p,c in zip(ps,l):assert loc(p)[0]==c
    assert loc(b[s][1])[0]==ids[1]
    N=len(J)//2
    assert i<j<k<i+N and k<len(J)
    assert all(loc(J[q][1])==(ids[-1],J[q][0]) for q in (i,j,k,i+N))
    assert J[i][0]<J[j][0]<J[k][0]<J[i+N][0]
    assert J[i+N][1]==neg(J[i][1])
    assert all(lead([ps[0],a,c],1)==1 for a,c in combinations(ps[1:],2))
    S=list(map(integral,ps[1:]))
    X=integral(ps[0])
    L,M,R=[integral(J[q][1]) for q in (i,j,k)]
    B=integral(b[s][1])
    H=Quartic(S+[M],X);G=Quartic(S+[B],X)
    assert H.at(X)==G.at(X)==-1
    assert H.at(B)==1 and G.at(L)==-1
    deriv=H.det(polarized(M,X,3))
    brackets=[lead([X,p,M],1) for p in S]
    assert deriv and all(brackets)
    active=[deriv*z for z in brackets]
    pair=[lead([X,S[0],T],1) for T in (L,R)]
    assert pair[0]==pair[1]!=0
    assert active==sorted(active)
    hc,gc=H.chord(L,R),G.chord(L,R)
    assert hc==gc==[-1]*5
    Q=co(S+[M]);q=triangles(Q)
    assert classify(Q)=='hyper'
    for a,c,d in q.values():
        assert abs((c[0]-a[0])*(d[1]-a[1])-(c[1]-a[1])*(d[0]-a[0]))==1
    return dict(group=g,orbit=r['orbit_index'],seed=seed,J_indices=[i,j,k],
       J_ranks=[J[t][0] for t in (i,j,k,i+N)],B_index=s,
       lifted_marks=[list(map(str,v))for v in [*ps,J[i][1],J[j][1],J[k][1],b[s][1]]],
       derivative=deriv,brackets=brackets,active_brackets=active,
       safe_ray=pair,f=(-3 if active[0]>0 else 0),
       chord_H=hc,chord_G=gc,primitive_triangles=len(q),
       coefficients=[[u,v,h,c] for (u,v),(h,c) in Q.items()])
if __name__=='__main__':
    out=[]
    for args in TABLE:
        d=check(*args)
        out.append(d)
        print('PASS',d['group'],d['orbit'],d['J_ranks'],d['chord_H'],d['chord_G'])
    Path('q46top_bridge_receipts.json').write_text(json.dumps(out,indent=2)+'\n')
