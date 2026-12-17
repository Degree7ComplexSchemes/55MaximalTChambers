"""Exact signed-power coefficient vectors at r=2^-48.
Read q50_endpoints.json in the listed monomial order. For any pair (s,h)
the rational coefficient is s * 2**(-h), exactly. Use an integer exponent
shift for the homogeneous integer vector. Do not evaluate via floats.
"""
from q50rows import q,table
from itertools import combinations
import json
from pathlib import Path
if not __debug__:raise RuntimeError('Enable assertions')
def data(n):
 if n in table:
  pts={(i,j):((-1 if v[0]=='-'else 1),int(v[1:]))for j,S in enumerate(table[n])for i,v in enumerate(S.split())}
 else:
  b,h,z=q.lift(n)
  pts={}
  for i,j in q.P7:
   e=(1,0,0,0,1,4,9,16)[j]
   if j in (1,2,3):s,m=(-1)**b[i,j],h[i,j]
   else:s,m=(-1)**(i+1 if j==0 else i*j),100*(7*i*i+j*i)
   pts[i,j]=(s,m+100000*e)
 H={k:h for k,(s,h)in pts.items()}
 P={k:int(s<0)for k,(s,h)in pts.items()}
 assert set(pts)==set(q.P7)and min(H.values())==0
 def gap(a,b,c,v):
  d=q.area(a,b,c)
  return H[v]-d*(H[a]*q.area(v,b,c)+H[b]*q.area(a,v,c)+H[c]*q.area(a,b,v))
 L=[t for t in combinations(q.P7,3) if abs(q.area(*t))==1 and all(gap(*t,v)>=1 for v in q.P7 if v not in t)]
 assert len(L)==49 and len(set(L))==49
 assert q.canonical_twists(list(q.actual_twists(L,P)))==q.canonical_twists(q.T['orbits'][n])
 return {'orbit':n,'group_size_before':q.group[n],'coefficients':[[pts[v][0],48*H[v]]for v in q.P7], 'integer_shift':48*max(H.values())}
assert (36-1)*49<2**12 and 48==4*12
assert max(abs(q.area(*t))for t in combinations(q.P7,3))==49
J={'convention':'Each [s,h] means the rational number s*2^(-h). The integer representative uses s*2^(integer_shift-h) instead.','monomials_XYZ':[[i,j,7-i-j]for i,j in q.P7],'pairs':[[24903,21819],[24854,24827]],'vectors':[data(n)for n in (24903,21819,24854,24827)]}
file=Path('q50_endpoints.json')
if file.exists():assert J==json.loads(file.read_bytes())
else:file.write_text(json.dumps(J,indent=2)+'\n',encoding='utf-8')
print('PASS four exact rational vectors',[(s['orbit'],s['group_size_before'],s['integer_shift']) for s in J['vectors']])
