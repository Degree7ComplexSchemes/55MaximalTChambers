"""Independent quotient of the supplied atlas graph by the three geometric edges."""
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
assert root(Q[1])==root(24855)!=root(23570)==root(Q[8])==root(5842)
join(24855,23570)
size=count()
assert len(size)==55 and size[root(24855)]==9
assert sorted({size[root(v)]for v in Q.values()})==[9,844,1650]

# Match every final graph component to one, and only one, earlier lower label.
from zipfile import ZipFile
with ZipFile("septic_lower55_certificate_20261214.zip") as z:
 assert z.read('input/tcurve_class_representatives.json')==Path('input/tcurve_class_representatives.json').read_bytes()
 L=json.loads(z.read("septic_55_integer_vectors.json"))
P=L['exponents'];low=L['representatives']
assert len(low)==55
bank={a['orbit_index']:a for a in rows}
from q49strip import P7,actual_twists,canonical_twists
for i,row in bank.items():
 tris=[tuple(sorted(map(tuple,t)))for t in row['triangles']]
 phase=dict(zip(P7,row['phase'],strict=True))
 assert canonical_twists(list(actual_twists(tris,phase)))==canonical_twists(T['orbits'][i])
links={tuple(sorted((e['a'],e['b'])))for e in T['connections']+read('tcurve_excursions')['excursions']}
assert {(5072,23570),(5072,5842)}<=links
print('PASS all 58 signed representatives in their named orbits and the two old links via 5072')
seen=set();atlas=[];label={}
for j,rec in enumerate(low,1):
 a=rec['orbit']
 r=bank[a];ids=sorted(rec['same_label_orbits'])
 assert not seen.intersection(ids) and a in ids
 seen.update(ids)
 assert {root(i)for i in ids}=={root(a)}
 assert root(a)not in label
 assert sum(bank[i]['orbits_in_class']for i in ids)==size[root(a)]
 assert all(bank[i]['signature_witness_id']==r['signature_witness_id']for i in ids)
 label[root(a)]=j
 V=rec['coefficients_hex']
 h=r['heights'];sg=r['phase']
 assert len(V)==len(h)==len(sg)==36
 assert all(int(x,16)==(-1)**bit << (max(h)-t)for x,bit,t in zip(V,sg,h))
 atlas.append(dict(id=j,signature=r['signature_witness_id'],complex_scheme=r['complex_scheme'],jump=r['jump'],annulus=rec['annulus'],representative=a,old_representatives=ids,orbits=size[root(a)],coefficients_hex=V))
assert seen==set(bank)and len(label)==55 and sum(x['orbits']for x in atlas)==24907
assert P==[[i,j,7-i-j]for i in range(8) for j in range(8-i)]
assignment=[label[root(i)]for i in range(len(p))]
for r in atlas:
 if len(r['old_representatives'])>1 or r['signature']=='tc:46':
  print(r['signature'],r['old_representatives'],'winding label',r['annulus'],'size',r['orbits'])
R=json.loads(Path("q51p_endpoints.json").read_bytes())
V={}
for row in R:
 if row['orbit']in (24855,23570):
  assert len(row['ph'])==len(row['h'])==36
  V[str(row['orbit'])]=[hex((-1)**b << (48*(max(row['h'])-t)))for b,t in zip(row['ph'],row['h'])]
out=dict(monomials_XYZ=P,representatives=atlas,orbit_to_id=assignment,last_merger_endpoints_integer_hex=V)
file=Path("cess55_atlas.json")
if file.exists():assert out==json.loads(file.read_bytes())
else:file.write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
print('PASS all 24907 orbits accounted for. Upper partition exactly equals the lower partition of the 58 old representatives.')
