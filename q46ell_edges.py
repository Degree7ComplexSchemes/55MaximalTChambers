from q46pencil import setup, Random, marks, m
from dec13_lower51 import maximizing_face, determinant
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import json

def pts(d):return [(i,j)for i in range(d+1)for j in range(d+1-i)]
def det(A,B):return A[0]*B[1]-A[1]*B[0]
def dot(A,B):return A[0]*B[0]+A[1]*B[1]
def sub(A,B):return A[0]-B[0],A[1]-B[1]
def add(A,B):return A[0]+B[0],A[1]+B[1]
def mul(A,b):return A[0]*b,A[1]*b
def va(H,x):return max(h+dot(x,v) for v,(h,c)in H.items())
def co(marks):
 assert len(marks)==14
 p=pts(4);out={}
 for j,v in enumerate(p):
  q=p[:j]+p[j+1:]
  w=[[dot(t[3:5],b)for b in q]for t in marks]
  gaps=maximizing_face(w)
  h=sum(r[0]+g[0]for r,g in zip(w,gaps))+sum(y+x for x,y in zip(w[0][1:],gaps[0][1:]))-13*(w[0][0]+gaps[0][0])
  d=(-1)**j*determinant([[0 if z else (t[0]*t[2])**b[0]*(t[1]*t[2])**b[1]*(1<<(dot(t[5:],b)+4*max(0,-t[-2],-t[-1])))for b,z in zip(q,g)] for t,g in zip(marks,gaps)])
  out[v]=(h,d)
 return out
def triangles(H):
 q={}
 for i,j,k in combinations(H,3):
  u,v=sub(j,i),sub(k,i); det0=det(u,v)
  if not det0:continue
  h=H[i][0]-H[j][0];k0=H[i][0]-H[k][0]
  x=(Q(h*v[1]-k0*u[1],det0),Q(k0*u[0]-h*v[0],det0))
  if x in q:continue
  z=H[i][0]+dot(i,x)
  if any(r+dot(a,x)>z for a,(r,c) in H.items()):continue
  q[x]=tuple(a for a,(r,c)in H.items()if r+dot(a,x)==z)
 return q
def trial(g,seed=0):
 ps,b,J,cs,pi=setup(g)
 row=next(t for t in json.load(open("input/tcurve_class_representatives.json"))["classes"] if t["orbits_in_class"]==g and t["signature_witness_id"]=="tc:46")
 F={p:(-1009*h,(-1)**e) for p,h,e in zip(pts(7),row["heights"],row["phase"])}
 if seed:ps=marks(pi,cs,Random(seed))
 return ps,b,J,cs,pi,F
def run():
 for g in (1650,808,32,8,4,1):
  ps,b,J,cs,pi,F=trial(g)
  for idx in [0,5,10,15]:
   H=co(list(map(m,ps[1:]+[J[idx][1]])))
   q=triangles(H)
   print(g,idx,'zero',len([1 for h,d in H.values()if not d]),'vertices',len(q),'types',Counter(len(w)for w in q.values()),'Ftrop',Counter(sum(r+dot(a,x)==z for a,(r,c)in F.items())for x in q for z in [va(F,x)]),flush=True)
if __name__=='__main__': run()
