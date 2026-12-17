"""Independent noncrossing-match and postcollision graph checks. Standard library."""
from itertools import product
from functools import lru_cache
ws=["CnClCDnDClCnCUlhAnAlAnAUlhlU","CnClCnClCnCUlhADnDAlAnAUlhlU"]
def cls(w,i):
 a=w[i];b=w[i-1];c=w[(i+1)%len(w)]
 if a=='n':return 'm'if b=='D' else 'p'
 if a=='D':return 'H'
 if a=='U':return 'M'
 if a=='h':return 'd'
 if a=='l':return 'L' if b in 'AC' else 'l'
@lru_cache(None)
def nets(j):
 if not j:return [()]
 W=[]
 a=j[0]
 for i in range(1,len(j),2):
  b=j[i]
  if ''.join(sorted([a[1],b[1]]))not in ['mp','Mp','Hd','Ll']:continue
  for s,t in product(nets(j[1:i]),nets(j[i+1:])):
   W.append(((a,b),)+s+t)
 return W
def check(w):
 p=tuple((i,cls(w,i))for i,a in enumerate(w)if a not in 'AC')
 assert len(p)==18 and w.count('C')==6 and w.count('A')==4
 assert sum((a in 'Uh')!=(b in 'Uh')for a,b in zip(w,w[1:]+w[:1]))==10
 M,=nets(p)
 print(w,[(a[0],b[0]) for a,b in M])
 plain=w.replace('D','')
 assert plain=='CnClCnClCnCUlhAnAlAnAUlhlU'
 idx={i:k for k,i in enumerate(i for i,x in enumerate(w)if x!='D')}
 nstar=w.index('DnD')+1
 star=[idx[nstar]];ordinary=[]
 for ((i,a),(j,b))in M:
  if w[i]=='D' or i==nstar:star.append(idx[j])
  elif w[j]=='D' or j==nstar:star.append(idx[i])
  else:ordinary.append((idx[i],idx[j]))
 ordinary.sort();star.sort()
 assert ordinary==[(1,25),(3,24),(7,12),(9,11),(17,22),(19,21)]
 assert star==[5,13,15,23] and ''.join(plain[i] for i in star)=='nhnh'
 assert all(all(i<t<j for t in star) or all(t<i or t>j for t in star) for i,j in ordinary)
 print('After splitting the pole',plain,ordinary,star,'special n',idx[nstar])
 return plain,ordinary,star
assert __debug__
if not __debug__:raise RuntimeError('Enable assertions')
assert check(ws[0])==check(ws[1])
