"""Check the second merger by tracing all face boundaries, including contractions."""
from q50net import words, match, record, slots
from q51p_faces import arc

target = {'A': 0, 'D': 0, 'V': 0, 'P': 2, 'Q': 4, 'U': 4, 'S': 4,'N': 1, 'H': 7, 'h': 5}
def typed(word):
    value=False
    sign=True
    out=[]
    for i,k in enumerate(word):
        if k in ('D','P'):
            sign=not sign
        if k=='W':
            k='h' if word[i-1]=='Q' else 'H' if sign else 'N'
        out.append(k)
    return out

def graph(word):
    ends=slots(word)
    matching,=match(word)
    paired=record(word,matching)
    return typed(word), [vertex for _,_,vertex in ends], {i:j for i,(_,_,j) in enumerate(paired)}

def face_test(G, label):
    alphabet, vertices, pairs = G
    n=len(alphabet)
    star=any(v is None for v in pairs.values())
    row=[[ (i-1)%n, *[n if pairs[k] is None else vertices[pairs[k]] for k,v in enumerate(vertices)if v==i], (i+1)%n] for i in range(n)]
    if star:
        row.append([vertices[k]for k in reversed(sorted(k for k,v in pairs.items()if v is None))])
    tv=[target[t]for t in alphabet]+([4] if star else [])
    boundary={(i,(i+1)%n)for i in range(n)}
    total={ (i,j)for i,r in enumerate(row)for j in r if (j,i) not in boundary}
    assert all(len(set(r))==len(r) and all(i in row[j] for j in r)for i,r in enumerate(row))
    whilev=total.copy()
    faces=0
    res={}
    while whilev:
        begin=min(whilev)
        a,b=begin
        ls=[]
        loop=[]
        while True:
            whilev.remove((a,b))
            loop.append((a,b))
            ls.append(arc(tv[a],tv[b]))
            a,b=b,row[b][(row[b].index(a)+1)%len(row[b])]
            if (a,b)==begin:
                break
        v=sum(ls)
        assert abs(v)==8 and all(u*v>0 for u in ls), (label,loop,ls)
        faces+=1
        for edge in loop:res[edge]=v
    assert faces==30
    assert all(res[i,j]==-res[j,i] for i,j in total-boundary)
    assert len(row)-sum(map(len,row))//2+faces==1
    print(label, faces, 'PASS')

def contract(g, i, symbol):
    letters, vertices, pairs=g
    return (letters[:i]+[symbol]+letters[i+3:],
            [v if v<i else i if v<i+3 else v-2 for v in vertices], pairs)

prepared=[]
for label,w,ind in zip([24854,24827],words, [list(range(64,53,-2)),list(range(42,48,2))]):
    face_test(graph(w), str(label)+' endpoint')
    for j in ind:
        face_test(contract(graph(w),j,'V'),str(label)+' pole contraction '+str(j))
        w=w[:j]+w[j:j+3][::-1]+w[j+3:]
        face_test(graph(w),str(label)+' crossing '+str(j))
    g=graph(w)
    i=w.rindex('QWQ')
    face_test(contract(g,i,'U'),str(label)+' Q contraction')
    letters,vertices,pairs=g
    before=[k for k,v in enumerate(vertices)if i<=v<i+3]
    assert len(before)==3
    deleted=[before[0],before[2]]
    retained=[k for k in range(len(vertices)) if k not in deleted]
    remap={j:k for k,j in enumerate(retained)}
    new_pairs={remap[k]:None if k==before[1]or pairs[k]in before else remap[pairs[k]] for k in retained}
    new_vertices=[v if v<i else i if v<i+3 else v-2 for v in [vertices[k]for k in retained]]
    g=(letters[:i]+['H']+letters[i+3:],new_vertices,new_pairs)
    face_test(g,str(label)+' split')
    prepared.append(g)

g=prepared[0]
for j in (50,48):
    labels,vertices,pairs=g
    assert [labels[j],labels[j+1],labels[j+2]] in (['D','H','A'],['D','N','A'])
    face_test(contract(g,j,'V'),f'final pole contraction {j}')
    new='N' if labels[j+1]=='H' else 'H'
    original=[v for v in vertices if j<=v<j+3]
    assert original==[j+1,j+2],original
    indices=[k for k,v in enumerate(vertices)if j<=v<j+3]
    new_vertices=list(vertices)
    for k,value in zip(indices,(j,j+1)):new_vertices[k]=value
    g=labels[:j]+['A',new,'D']+labels[j+3:],new_vertices,pairs
    face_test(g,f'final crossing {j}')
assert g==prepared[1]
print('PASS same terminal split net')

