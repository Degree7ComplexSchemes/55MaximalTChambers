"""Verify failure of the unrestricted nine-mark placement on fixed septics."""
from abel53_verify import *
def run():
    bank=load('input/tcurve_class_representatives.json')['classes']
    rest=load('abel53_halfplanes.json')
    assert {d['orbit'] for d in rest}=={261,5907,24854,5842,17880,24855}
    for d in rest:
        row,=[a for a in bank if a['orbit_index']==d['orbit']]
        assert row['orbits_in_class']==d['group']
        ids,loc=arcs(row)
        p=[point(t) for t in d['points']]
        assert loc(p[0])[0]==ids[0] and len(p)==14
        assert {loc(q)[0]for q in p[1:]}==set(ids[2:15])
        assert all(strict([p[0],p[i+1],p[j+1]],1)==1 for i,j in combinations(E,2))
    print('All six remaining representatives have a transitive angular order.')
    for group in (1650,8):
        d=load('d14tangent_switch_%d.json'%group)
        row,=[a for a in bank if a['orbit_index']==d['orbit']]
        assert row['orbits_in_class']==group and row['signature_witness_id']=='tc:46'
        ids,loc=arcs(row)
        A=tuple(d['A'])
        assert len(A)==len(set(A))==9
        previous=None
        for key in ('original','changed'):
            c=d[key]
            p=[point(v) for v in c['samples']]
            B=point(c['B'])
            who=[loc(i)[0] for i in p]
            assert len(p)==14 and who[0]==ids[0] and set(who[1:])==set(ids[2:15])
            if previous is not None: assert previous==who
            previous=who
            assert loc(B)[0]==ids[1]
            assert all(strict([p[0],p[1+i],p[1+j]],1)==1 for i,j in combinations(E,2))
            def h(t):return strict([t]+[p[1+i] for i in A],3)
            a,b=h(p[0]),h(B)
            if key=='original':
                assert a==-b
                J=[point(t) for t in c['J']]
                positions=[loc(t)[1] for t in J]
                assert len(positions)==6 and all(loc(t)[0]==ids[-1] for t in J)
                assert positions==sorted(set(positions))
                v=[h(t)for t in J]
                assert all(e==-f for e,f in zip(v,v[1:]+v[:1]))
            else:
                assert a==b
            print(group,d['orbit'],A,key,'cubic at I and B',a,b)
    print('The same nine labeled ovals admit different placements on each fixed curve.')
if __name__=='__main__':run()
