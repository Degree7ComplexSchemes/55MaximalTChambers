"""Two new separations and a replay of the previous census lower bound. Python 3.10+."""
from pathlib import Path
from itertools import combinations, permutations
from fractions import Fraction
from math import prod
import json
import dec13_lower51 as old
from d14graph_check import arcs,point,M1,M2,M3,leading
if not __debug__: raise SystemExit("Run with assertions enabled.")
HERE=Path(__file__).resolve().parent
def load(name):
    return json.loads((HERE/name).read_text())
E=tuple(range(13))
T=tuple(combinations(range(9),3))
def strict(m,d):
    mon={1:M1,2:M2,3:M3}[d]
    v=leading(m,mon)
    assert v in (-1,1)
    assert all((1009*w).denominator==1 for p in m for w in p[3:5])
    weights=[[a*int(1009*p[3])+b*int(1009*p[4]) for a,b in mon] for p in m]
    gaps=old.maximizing_face(weights)
    mat=[]
    for (x,y,z,u,w,h,k),row in zip(m,gaps):
        mat.append([0 if gap else x**a*y**b*z**(d-a-b)*(1<<(a*h+b*k+d*(abs(h)+abs(k))))
                    for (a,b),gap in zip(mon,row)])
    assert old.sg(old.determinant(mat))==v
    return v

def all_maps(f,h):
    def extend(s,pi,free):
        i=len(pi)
        if not free:
            yield (s,pi)
            return
        for j in sorted(free):
            if all(f[i,a]==s*h[j,t] for a,t in enumerate(pi)):
                yield from extend(s,pi+(j,),free-{j})
    return [v for s in (1,-1) for v in extend(s,(),set(E))]

def check(doc,row):
    assert row['orbits_in_class']==doc['group'] and row['orbit_index']==doc['orbit']
    ids,locate=arcs(row)
    ids2,k,contacts,tw=old.chart(row)
    assert k==1 and ids2==[ids[0],*ids[2:15],ids[1],ids[15]]
    marks=list(map(point,doc['points']))
    x=marks[0]
    p=marks[1:]
    assert len(p)==13 and locate(x)[0]==ids[0]
    assert {locate(q)[0] for q in p}==set(ids[2:15])
    B=point(doc['B'])
    J=list(map(point,doc['J']))
    assert locate(B)[0]==ids[1] and all(locate(q)[0]==ids[-1] for q in J)
    for q in marks+[B]+J:
        u,v=q[3:5]
        choices=[(i,j) for sg,i,j,m,n in contacts[locate(q)[0]]
                 if q[:3]==sg and (m[0]-u)*(n[0]-u)+(m[1]-v)*(n[1]-v)<0
                 and (m[0]-u)*(n[1]-v)==(n[0]-u)*(m[1]-v)]
        assert len(choices)==1
    ranks=[locate(q)[1] for q in J]
    assert len(ranks)==6 and all(a<b for a,b in zip(ranks,ranks[1:]))
    f={(i,j):strict([x,p[i],p[j]],1) for i,j in combinations(E,2)}
    f.update({(j,i):-v for (i,j),v in list(f.items())})
    A=tuple(i for i in E if i not in doc['omitted'])
    assert len(A)==9
    cycle=next(t for t in permutations(A,3) if all(f[i,j]>0 for i,j in zip(t,t[1:]+t[:1])))
    H=lambda q:strict([q]+[p[i] for i in A],3)
    s,t=H(x),H(B)
    assert s==-t
    js=[H(q) for q in J]
    assert all(a==-b for a,b in zip(js,js[1:]+js[:1]))
    rec=dict(orbit=doc['orbit'],group=doc['group'],A=A,cycle=cycle,
             inner=s,container=t,J_ranks=ranks,J_signs=js)
    return rec,f,x,p

def residue(rec,f,x,p):
    A=rec['A']
    s={i:1 if i==A[0] else f[A[0],i] for i in A}
    order=sorted(A,key=lambda i:sum(s[i]*s[j]*f[i,j]<0 for j in A if i!=j))
    assert order[0]==A[0] and all(s[i]*s[j]*f[i,j]>0 for i,j in combinations(order,2))
    signs={}
    levels={}
    for t in T:
        val=strict([p[order[i]] for i in t],1)*prod(s[order[i]] for i in t)
        signs[t]=val
        candidates=set()
        for a,i in enumerate(t):
            if i and i-1 not in t:
                parent=t[:a]+(i-1,)+t[a+1:]
                candidates.add(levels[parent]+int(signs[parent]!=val))
        assert len(candidates)==int(t!=T[0])
        levels[t]=next(iter(candidates),0)
    parts={}
    for a in T:
        if 0 not in a:continue
        left=sorted(set(range(9))-set(a))
        for b in combinations(left,3):
            if left[0] not in b:continue
            c=tuple(i for i in left if i not in b)
            parts[a,b,c]=levels[a]+levels[b]+levels[c]
    assert len(parts)==280
    low=min(parts.values())
    high=max(parts.values())
    assert high==low+2
    rec.update(order=order,sheet=[s[i] for i in order],
               triple_signs=''.join('+' if signs[t]>0 else '-' for t in T),
               levels=[levels[t] for t in T],min_sum=low,max_sum=high,
               min_partition=min(parts,key=parts.get),max_partition=max(parts,key=parts.get),
               residue=high%3)
    print(rec['group'],rec['orbit'],'min/max',low,high,'residue',high%3)
    return high%3

def compare(left,right):
    a,f,x,p=left
    b,h,y,q=right
    assert a['A']==b['A']
    maps=all_maps(f,h)
    assert (1,E) in maps
    out=dict(groups=[a['group'],b['group']],endpoints=[a,b],matches=[])
    for eps,m in maps:
        why=dict(epsilon=eps,permutation=m)
        if m==E:
            assert eps==1 and residue(*left)!=residue(*right)
            why['excluded_by']='elliptic residue'
        else:
            t=(0,1,2,4,5)
            assert f[0,2]==f[2,5]==f[5,0]==1
            a1=strict([x]+[p[i] for i in t],2)
            b1=strict([y]+[q[m[i]] for i in t],2)
            assert a1==-b1
            why.update(excluded_by='anchored conic',five=t,values=[a1,b1])
        out['matches'].append(why)
    print(len(maps),'maps checked and excluded')
    return out

def run():
    data=load('abel53_marks.json')
    bank={r['orbit_index']:r for r in load('input/tcurve_class_representatives.json')['classes']}
    rows=[check(d,bank[d['orbit']]) for d in data]
    proofs=[compare(rows[0],rows[1]),compare(rows[2],rows[3])]
    previous=old.run(save=False)
    assert len(previous)==51
    groups=[list(a)for a in previous]
    for pair in proofs:
        i,j=[e['orbit']for e in pair['endpoints']]
        bucket,=[a for a in groups if set(a)=={i,j}]
        groups.remove(bucket)
        groups.extend([[i],[j]])
    assert len(groups)==53 and len(bank)==58
    assert sorted(sum(groups,[]))==sorted(bank)
    remaining=[a for a in groups if len(a)>1]
    assert len(remaining)==1 and len(remaining[0])==6
    print('New lower count',len(groups),'remaining unresolved set',remaining[0])
    result=dict(lower_bound=len(groups),previous=previous,comparisons=proofs,buckets=groups)
    (HERE/'abel53_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    vectors=[]
    for g in groups:
        r=bank[g[0]]
        mx=max(r['heights'])
        c=[hex((-1)**p*(1<<(mx-h)))for h,p in zip(r['heights'],r['phase'])]
        assert len(c)==36
        vectors.append(dict(orbit=g[0],coefficients_hex=c))
    v=dict(exponents=[(i,j,7-i-j)for i,j in old.P],representatives=vectors)
    (HERE/'abel53_vectors.json').write_text(json.dumps(v,separators=(',',':'))+'\n')
if __name__=='__main__':run()
