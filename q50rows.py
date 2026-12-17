"""Check both normalized cubic endpoints against the atlas."""
import q49strip as q
from itertools import combinations
if not __debug__:raise RuntimeError('Enable assertions.')
table={
24854:['+154 +121 +89 +59 +31 +4 +8 +13','+104 -70 +39 -10 -1 +2 -5','+56 +21 -4 +0 +0 +2','+9 +0 +3 +7 +13','-18 +18 -20 +25','+39 +38 +39','-61 +61','+85'],
24827:['-27 +18 -10 +4 -0 +13 -30 +48','-22 -12 -5 -0 +4 +18 +34','-19 +8 -2 -1 -10 +25','-25 +12 -0 +4 +18','-32 +37 -44 +52','+83 +87 +93','-135 +140','+189']}
def check(n):
 import json
 row,=[s for s in json.load(open('q49cubic_odd.json'))if s['orbit']==n]
 A={};H={};e={};idx=0 if n==24854 else 1
 for j,S in enumerate(table[n]):
  for i,t in enumerate(S.split()):
   A[i,j]=int(t[0]=='-')
   H[i,j]=int(t[1:])
   e[i,j]=max(0,j-3)**2
 assert set(H)==set(q.P7)
 assert [1024*H[p]for p in q.P7]==row['h']
 assert [(A[i,j]+idx*(i+1))%2 for i,j in q.P7]==row['ph']
 assert row['axis']==idx and row['g']==q.group[n]==(32 if idx==0 else 4)
 def gap(h,a,b,c,v):
  d=q.area(a,b,c)
  return abs(d)*h[v]-(1 if d>0 else -1)*(h[a]*q.area(v,b,c)+h[b]*q.area(a,v,c)+h[c]*q.area(a,b,v))
 tri=[t for t in combinations(q.P7,3) if q.area(*t) and all(gap(H,*t,p)>0 for p in q.P7 if p not in t)]
 assert len(tri)==49 and all(abs(q.area(*t))==1 for t in tri)
 assert all(gap(e,*t,p)>=0 for t in tri for p in q.P7 if p not in t)
 assert sum(all(j<=3 for i,j in t)for t in tri)==33
 E=q.encode(q.T['orbits'][n],((idx+2)%3,idx,(idx+1)%3))
 assert set(q.actual_twists(tri,A))==E
 assert all(A[7-j,j]==0 for j in range(3,8))
 events=[]
 for j in range(3,7):
  slopes=[H[i+1,j]-H[i,j]for i in range(7-j)]
  assert slopes==sorted(set(slopes))
  for i,t in enumerate(slopes):
   a=(-1)**(1+A[i,j]+A[i+1,j])
   events.append((a,t*a,j))
 assert len(events)==10
 assert [(a[2],b[2])for a,b in combinations(events,2)if a[:2]==b[:2]]==[(4,6)]
 word=''.join(str(j)for a,b,j in sorted(events))
 assert word==('3335534644' if n==24854 else '3553334644')
 assert [''.join(a for a in word if a in b)for b in ('34','45','56')]==['3333444','55444','556']
 print(n,q.group[n],word,sorted(E))
if __name__=='__main__':
 for n in table:check(n)
 print("PASS both normalized cubic endpoints including signed outer rows")
