"""Independent quotient of the supplied atlas graph by the two new geometric edges."""
from pathlib import Path
import json
from collections import Counter
if not __debug__:raise RuntimeError("Assertions required")
def read(file):return json.loads(Path("input",file+".json").read_bytes())
T=read("tcurve_connections")
p=list(range(len(T["orbits"])))
def root(i):
 while i!=p[i]:
  p[i]=p[p[i]]
  i=p[i]
 return i
def join(a,b):p[root(a)]=root(b)
def count():
 q=Counter(map(root,range(len(p))))
 print("groups",len(q),"orbits",len(p))
 return q
for e in T["connections"]:join(e["a"],e["b"])
assert len(p)==24907 and len(count())==62
for e in read("tcurve_excursions")["excursions"]:join(e["a"],e["b"])
size=count(); assert len(size)==58
rows=read('tcurve_class_representatives')["classes"]
assert len(rows)==len({root(r['orbit_index'])for r in rows})==58
assert all(size[root(r["orbit_index"])]==r["orbits_in_class"]for r in rows)
Q={r["orbits_in_class"]:r["orbit_index"]for r in rows if r["signature_witness_id"]=="tc:46"}
assert sorted(Q)==[1,4,8,32,808,1650]
assert root(Q[4])==root(24903)!=root(21819)==root(Q[808])
print("Representative indices before",Q)
join(24903,21819)
size=count(); assert len(size)==57 and size[root(24903)]==812
assert root(Q[32])==root(24854)!=root(24827)==root(Q[4])
join(24854,24827)
size=count()
assert len(size)==56 and size[root(24854)]==844
for g in sorted(Q):print(g,'representative',Q[g],'component',root(Q[g]),'new size',size[root(Q[g])])
assert len(set(root(i) for i in Q.values()))==4
print("PASS 56 groups after both geometric identifications.")
