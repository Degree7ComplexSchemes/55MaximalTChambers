"""Oriented face audit of the 24855 / 23570 marked cubic surgery.

Standalone Python 3, no third-party dependencies. Inputs are the two event
words and the unique upper slot matching checked in q51d_surgery.py.
The proof of necessity of that matching, the endpoint root isolations and
the analytic lifting are separate. Here all edge lengths are exact integers.

Orient the target RP^1 by increasing real value. Use an angular parameter
of period 8 taking infinity to 0, 0 to 2, and 1 to 4. Put the negative
maximum at 1, the minimum above 1 at 7, and the maximum above 1 at 5.
These integers represent ordered locations on the circle, not the values
of the rational function. Every edge lies in a single component of the
complement of {0,2,4} except for its ends. The directed length is the
unique displacement modulo 8 with this property. In particular a move
from infinity to target value 1 is -4, since the other half-circle passes
through target value 0. An allowed value interpolation preserves each
arc's direction and range and hence preserves all integer windings.

Each row below is an upper disk. Boundary vertices are read in increasing
oriented cyclic order. At each vertex interior ends are numbered from the
previous boundary half-edge to the next. The interior vertex, when present,
has the reverse cyclic order on its four legs for this face traversal.
We check the complete rotation system rather than sampling one boundary
edge per face. Some faces meet the real circle only in vertices.
"""
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

WORDS = (
    "AQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQTWDWDWDWDQWQDWDWDWDWDWDWDWDWDWDW",
    "AQDPQPDQWQDPQPDQWQDPQPAPQPDQWQDPQPDQDWDWDWDWDWDWDWDQWQDWDWDWDWDWDWTW",
)
# Slot indices, not letter positions. The same 29 pairs occur at both ends.
PAIRS = (
    (0,3),(1,2),(4,57),(5,56),(6,7),(8,55),(9,10),(11,54),(12,53),
    (13,52),(14,15),(16,51),(17,18),(19,50),(20,49),(21,48),(22,47),
    (23,46),(24,45),(25,44),(26,43),(27,42),(28,29),(30,41),(31,32),
    (33,40),(34,39),(35,38),(36,37),
)
assert sorted(t for e in PAIRS for t in e) == list(range(58))
assert all(not (a<c<b<d) for a,b in PAIRS for c,d in PAIRS)
# N negative maximum, H minimum above 1, h maximum above 1
# U contracted QhQ over 1, V contracted DWT over infinity, X upper Q star
VALUE = dict(A=0, T=0, D=0, V=0, P=2, Q=4, U=4, X=4, N=1, H=7, h=5)
ENDS = dict(A=1, T=3, D=0, V=4, P=2, Q=1, U=3, X=4, N=1, H=1, h=1)

def arc(x, y):
    assert x != y
    options = []
    for m in [-1,0,1]:
        z = y+8*m
        lo,hi = sorted((x,z))
        if not any(t % 8 in (0,2,4) for t in range(lo+1,hi)):
            options.append(z-x)
    a, = options
    return a

def audit(w, split, name):
    n = len(w)
    positions = [i for i,c in enumerate(w) for _ in range(ENDS[c])]
    if split:
        # Replace old slots 45,46,47 by a single slot 45 toward the star.
        # No other index changes if the *old* labels are retained.
        assert len(positions) == 56
        old = list(range(46))+list(range(48,58))
        arms = [22,23,24,45]
        pairs = [(a,b) for a,b in PAIRS if b not in (45,46,47)]
        assert {a for a,b in PAIRS if b in (45,46,47)} == {22,23,24}
    else:
        assert len(positions) == 58
        old = list(range(58))
        arms = []
        pairs = list(PAIRS)
    vertex = dict(zip(old,positions,strict=True))
    target = [VALUE[c] for c in w] + ([VALUE['X']] if split else [])
    partner = {}
    for a,b in pairs:
        partner[a],partner[b] = vertex[b],vertex[a]
    for a in arms:
        partner[a] = n
    assert set(partner)==set(old)
    # Rotation at each boundary vertex, with a reverse rotation at the star.
    rot = [[(i-1)%n] + [partner[j] for j in old if vertex[j]==i]
           + [(i+1)%n] for i in range(n)]
    if split:
        rot.append([vertex[j] for j in reversed(arms)])
    assert all(len(r)==len(set(r)) and i not in r for i,r in enumerate(rot))
    assert all(i in rot[j] for i,r in enumerate(rot) for j in r)
    # Sector count at every vertex is checked independently of face lengths.
    for i,r in enumerate(rot):
        signs = [arc(target[i],target[j])>0 for j in r]
        assert all(a!=b for a,b in zip(signs,signs[1:]))
        if i==n:
            assert signs[0]!=signs[-1]
    boundary = {(i,(i+1)%n) for i in range(n)}
    darts = {(i,j) for i,r in enumerate(rot) for j in r
             if (j,i) not in boundary}
    unseen = set(darts)
    turns = []
    sides = {}
    inside = 0
    while unseen:
        start = min(unseen)
        a,b = start
        loop = []
        while True:
            unseen.remove((a,b))
            loop.append((a,b))
            row = rot[b]
            a,b = b,row[(row.index(a)+1)%len(row)]
            if (a,b)==start:
                break
        lengths = [arc(target[i],target[j]) for i,j in loop]
        total = sum(lengths)
        assert abs(total)==8 and all(v*total>0 for v in lengths), (name,loop,lengths)
        assert len({i for i,j in loop}) == len(loop)
        turns.append(total)
        for e in loop:
            sides[e]=total
        if not set(loop) & boundary:
            inside+=1
    assert len(turns)==30
    assert all(sides[i,j] == -sides[j,i] for i,j in darts-boundary)
    # Euler characteristic of the upper disk, including its boundary graph.
    assert len(rot)-sum(map(len,rot))//2+len(turns)==1
    print(name,'faces',len(turns),'positive',turns.count(8),'negative',turns.count(-8),
          'without real edge',inside)
    return len(turns),inside

def typed(w):
    sign = 1
    out = ''
    for i,c in enumerate(w):
        if c in 'DP':
            sign=-sign
        if c=='W':
            c = 'h' if w[i-1]=='Q' else ('H' if sign==1 else 'N')
        out+=c
    assert sign==1
    return out

def split_state(k):
    assert 0 <= k <= 14
    prefix=typed(WORDS[0])[:36]
    assert prefix==typed(WORDS[1])[:36]
    row=''
    sign=1
    for i in range(15):
        if i==k:
            row+='T'
        else:
            row+='D'
            sign=-sign
        row+='H' if sign==1 else 'N'
    return prefix+row

def main():
    tests=[]
    for w,k in zip(WORDS,(0,14)):
        u=typed(w)
        tests.append(audit(u,False,'original '+str(k)))
        i=u.rindex('QhQ')
        slots=[p for p,c in enumerate(u) for _ in range(ENDS[c])]
        assert slots[45:48]==[i,i+1,i+2]
        tests.append(audit(u[:i]+'U'+u[i+3:],False,'Q contraction '+str(k)))
        assert u[:i]+'H'+u[i+3:] == split_state(k)
    for k in range(14,-1,-1):
        w=split_state(k)
        tests.append(audit(w,True,'split '+str(k)))
        if k:
            i=w.index('T')
            v=split_state(k-1)
            assert w[i-2:i+1] in ('DNT','DHT')
            assert v[i-2:i+1] == ('THD' if w[i-1]=='N' else 'TND')
            assert w[:i-2]+w[i+1:] == v[:i-2]+v[i+1:]
            tests.append(audit(w[:i-2]+'V'+w[i+1:],True,'pole contraction '+str(k)))
    assert len(tests)==33
    print('PASS',len(tests),'graphs,',sum(n for n,m in tests),
          'oriented upper face walks,',sum(m for n,m in tests),'without real edge.')

if __name__=='__main__':
    main()
