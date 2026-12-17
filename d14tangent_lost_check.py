"""Check loss of the condition that x lies inside the cubic oval and A lies on K."""
from d14graph_check import *
def run():
 data=json.loads((HERE/'d14tangent_lost_8.json').read_text())
 bank=json.loads((HERE/'input/tcurve_class_representatives.json').read_text())
 row=next(r for r in bank['classes']if r['orbit_index']==data['orbit'])
 assert row['orbits_in_class']==data['group']==8
 assert row['signature_witness_id']=='tc:46'
 ids,loc=arcs(row)
 A=tuple(data['A'])
 assert A==(0,1,4,5,6,7,8,9,11)
 previous=None
 for key in ['initial','changed']:
  pts=[point(p)for p in data[key]]
  labels=[loc(p)[0] for p in pts]
  assert labels[0]==ids[0] and set(labels[1:])==set(ids[2:-1])
  if previous is not None:assert labels==previous
  previous=labels
  F={(i,j):leading([pts[0],pts[i+1],pts[j+1]],M1) for i,j in combinations(E,2)}
  assert set(F.values())=={1}
  F.update({(j,i):-s for (i,j),s in list(F.items())})
  def H(p):return leading([p]+[pts[i+1]for i in A],M3)
  z=H(pts[0])
  assert z==(-1 if key=='initial'else 1)
  if key=='initial':
   B=point(data['B'])
   assert loc(B)[0]==ids[1] and H(B)==-z
   J=[point(p)for p in data['J']]
   assert len(J)==6 and all(loc(p)[0]==ids[-1] for p in J)
   pos=[loc(p)[1]for p in J]
   assert all(i<j for i,j in zip(pos,pos[1:]))
   s=[H(p)for p in J]
   assert all(a and a==-b for a,b in zip(s,s[1:]+s[:1]))
   assert residue(A,F,pts)['residue']==[1]
   print('Original',z,H(B),s,'residue 1')
  else:
   # Evaluate differential by multilinearity in the first row.
   # Derivative toward x has entries x dot grad(monomial) at p.
   # Expand its 3 summands per monomial as at most three matrices.
   # Need compare weight levels across the entire row by a common DP.
   def jet(p,x):
    scale=1009
    assert all(scale%v.denominator==0 for w in pts for v in w[3:5])
    def term(y,m):
     i,j,k=m
     a,b,c,u,v,h,l=y
     return int(scale*(i*u+j*v)),a**i*b**j*c**k*Q(2)**(i*h+j*l)
    mm=[(i,j,3-i-j)for i,j in M3]
    row=[]
    for m in mm:
     t=[]
     for k in range(3):
      if not m[k]:continue
      e=tuple(int(k==i)for i in range(3))
      a,b=term(x,e);c,d=term(p,tuple(m[i]-e[i]for i in range(3)))
      t.append((a+c,b*d*m[k]))
     rank=max(u for u,v in t)
     row.append((rank,sum(v for u,v in t if u==rank)))
    dp={0:(0,1)}
    for r in [row]+[[term(pts[i+1],m)for m in mm]for i in A]:
     nx={}
     for mask,(prev,coef)in dp.items():
      for j,(u,v) in enumerate(r):
       if mask>>j&1:continue
       t=mask|(1<<j);a,b=nx.get(t,(-10**25,0));s=prev+u
       if a>s:continue
       nx[t]=(s,coef*v*(-1)**((mask>>(j+1)).bit_count())+(b if a==s else 0))
     dp=nx
    v=dp[1023][1]
    return (v>0)-(v<0)
   # x inside a compact oval would force every selected p to lie
   # on the odd branch if that oval is in the annulus. This check does
   # not decide whether x could remain inside while some p leaves K.
   seq=[jet(pts[i+1],pts[0])*z for i in A]
   assert seq==[1,1,1,-1,-1,-1,-1,0,1]
   print('New',z,seq)
 print('PASS change on one fixed representative, same labels and angular order.')
if __name__=='__main__':run()
