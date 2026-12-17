"""Compute the relative annulus residues. Exact leading-term tests only."""
from itertools import combinations
from pathlib import Path
from dec13_aux_six import chart
from q46ell_sides import *
from q46top_bridge_check import TABLE,check as bridge
from q46pencil import setup
from d14graph_check import arcs as registry
from collections import defaultdict
from itertools import product
def data(g,seed,j):
 H,F,q,mk=sample(g,j,seed)
 X,S=center(g,seed)
 ps,b,J,cs,pi=setup(g)
 ids=registry(next(row for row in json.load(open("input/tcurve_class_representatives.json"))["classes"] if row["signature_witness_id"]=="tc:46" and row["orbits_in_class"]==g))[0]
 labels={pi[0]:'I',ids[1]:'B',ids[-1]:'J',**{v:str(i)for i,v in enumerate(pi[1:])}}
 pair=defaultdict(list)
 for t,L in labels.items():
  for e,u,v in cs[t]:
   r,s=e
   Z=tuple(sg(a+b)for a,b in zip(r,s))
   a,b=sorted([tuple(map(abs,p[:2]))for p in e])
   pair[a,b].append((L,Z,mul(u,1009),mul(v,1009)))
 return H,F,q,mk,X,S,pair

from q46pencil import lead

from q46pencil import setup,m,Random,marks
def polarization(g):
 row=next(r for r in json.load(open('input/tcurve_class_representatives.json'))['classes'] if r['orbits_in_class']==g and r['signature_witness_id']=='tc:46')
 ids,cs=chart(row)
 ps,_,_,_,pi=setup(g)
 order=pi+[ids[1],ids[-1]]
 assert set(order)==set(ids) and len(order)==16
 rng=Random(11);co=[0]*16
 for n in range(100):
  L=list(map(m,marks(order,cs,rng)))
  for i in range(16):
   if co[i]==0:co[i]=(-1)**i*lead(L[:i]+L[i+1:],4)
  if all(co):break
 co=[z*co[-1] for z in co]
 assert co==[-1]+[(-1)**j for j in range(13)]+[-1,1],co
 return co

def word(d):
 assert set(d)<={1,-1} and d==sorted(d,reverse=True)
 return ''.join('+' if i>0 else '-' for i in d)

def check(g,seed,i,j,k,m0):
 rec=bridge(g,seed,i,j,k,m0)
 C=polarization(g)
 H,F,q,mk,X,S,pair=data(g,seed,j)
 assert rec['coefficients']==[[u,v,h,c] for (u,v),(h,c) in H.items()]
 ps,bpts,J,cs,pi,F2=trial(g,seed)
 assert F==F2 and mk==list(map(m,ps[1:]+[J[j][1]]))
 assert all(lead([(*S,*X,0,0),r,t],1)==1 for r,t in combinations(mk[:13],2))
 it=int(g==32)
 edge=(((2,1),(2,2)),((1,2),(2,2)))[it]
 I,E=pair[edge]
 A,B=X[::1-2*it];sigma,s=S[:2][::1-2*it];n=int(E[0])
 assert I[0]=='I' and I[1]==S and S[2]==1
 assert E[1]==(*(-sigma,s)[::1-2*it],1) and E[2:]==I[2:]
 assert n%2==1 and 0<n<12 and F[2,2][1]==1 and F[edge[0]][1]==-s
 assert leading(F,X)==[(2,2)]
 assert any((2*S[0],2*S[1],3) in e for e,v,w in cs[pi[0]])
 a,b=sorted([I[-1],I[-2]])
 T=a[1-it];u=(4*a[it]+b[it])//5
 assert a[it]<u<b[it] and T==b[1-it]
 p=(u,T)[::1-2*it]
 assert set(leading(F,p))==set(edge)
 fs=max(h+dot(p,t)-va(F,p) for t,(h,c) in F.items() if t[it]!=2)
 assert A>u and B>T and fs<0 and A+T+fs<u+B
 assert leading(H,p)==[(1,1)] and H[1,1][1]
 # Also interpolate through every component except I and E_n
 G=co(mk[:n]+mk[n+1:13]+[mk[13],m(bpts[0][1])])
 v,=leading(G,p)
 assert v[it]==1 and G[v][1]!=0
 D=[[lead([(*S,*X,0,0),t,(*(dx,s)[::1-2*it],1,*p,0,0)],1)
     for t in mk[:13]] for dx in (sigma,-sigma)]
 signs=[word(d) for d in D]
 assert D[0][0]==1 and D[0][-1]==-1 and (D[1][6]==1)==(n>6)
 assert D[1].count(1) in [n,n+1]
 sign=(-1)**(it+1)*s*sigma
 startpole=int(D[0][6]>0)
 arcpole=int(D[0][6]!=D[1][6])
 t=lambda j: -(j%2)+2*(j==6)
 assert sum(t(k) for k in range(13))==-4
 left=(sign-4*(startpole+arcpole)-1)//2
 N=(left+sum(t(j)for j in range(1,n)))%4
 assert N==((sign-1)//2-n//2)%4
 rev=(-N-2)%4
 return dict(group=g,orbit=rec['orbit'],seed=seed,polarization=C,center=list(map(str,X)),
   lift=S,marks_from_bridge=rec,variable='XY'[it],edge=edge,logs=p,inner_gap=-fs,
   pencil_margin=str(u+B-A-T-fs),directions=signs,exterior_index=n,dominant_H=leading(H,p)[0],
   dominant_G=v,half_turn=sign,initial_pole=startpole,L_change=arcpole,N=N,
   reverse=rev,label=sorted({N,rev}))

if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions required')
 out=[check(*row)for row in TABLE]
 parts=defaultdict(set)
 for r in out:
  print('PASS',r['group'],r['seed'],r['exterior_index'],r['directions'],r['half_turn'],r['N'],r['label'])
  parts[tuple(r['label'])].add(r['group'])
 assert dict(parts)=={(0,2):{1650},(3,):{4,32,808},(1,):{1,8}}
 assert sum(len(v)*(6-len(v)) for v in parts.values())==22
 Path('q47_annulus.json').write_text(json.dumps(out,indent=2)+'\n')
 print('11 separated pairs in tc:46. Four unresolved comparisons.')
