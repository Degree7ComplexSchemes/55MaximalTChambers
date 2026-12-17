from q46ell_edges import *
cases=list(zip((1650,808,32,8,4,1),(20,90,25,110,35,50)))
def leading(F,x):
 z=va(F,x)
 return [a for a,(r,c)in F.items()if r+dot(a,x)==z]
def arcs(q):
 for x,y in combinations(q,2):
  e=tuple(sorted(set(q[x])&set(q[y])))
  if len(e)==2 and (set(e)&{(1,1),(1,2),(2,1)}):yield x,y,e
def sweep(F,x,y):
 p=x
 while p!=y:
  xs=leading(F,p);n=sub(y,p)
  t=max(dot(a,n)for a in xs)
  z=va(F,p)
  ell=min([Q(1)]+[Q(z-dot(b,p)-h,dot(b,n)-t)for b,(h,c)in F.items()if dot(b,n)>t])
  assert ell>0
  r=add(p,mul(n,ell))
  yield p,r,[a for a in xs if dot(a,n)==t]
  p=r
def setup(g,idx):
 ps,b,J,cs,pi,F=trial(g)
 H=co(list(map(m,ps[1:]+[J[idx][1]])));q=triangles(H)
 return H,q,F
def tag(a):return ''.join(map(str,a))
def run():
 for g,idx in cases:
  H,q,F=setup(g,idx); print(g)
  for x,y,e in arcs(q):
   phases=list(sweep(F,x,y))
   print(*map(tag,e), *['.'.join(map(tag,v)) for p,r,v in phases],end='; ')
  print()
if __name__=='__main__':run()
