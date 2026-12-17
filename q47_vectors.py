"""Combine the prior 53 labels with the three annulus labels and write 55 integer septics."""
from pathlib import Path
from zipfile import ZipFile
from itertools import combinations
import json
if not __debug__:raise SystemExit('Assertions required')
source=Path('input/tcurve_class_representatives.json')
old=ZipFile("septic_lower53_certificate_20261214.zip")
assert source.read_bytes()==old.read(str(source.as_posix()))
prev=json.loads(old.read('abel53_receipt.json'))['buckets']
assert len(prev)==53
P=[[i,j,7-i-j] for i in range(8) for j in range(8-i)]
bank={a['orbit_index']:a for a in json.loads(source.read_text())['classes']}
assert len(bank)==58
ann={}
for r in json.loads(Path("q47_annulus.json").read_text()):
 i=r["orbit"]
 assert ann.setdefault(i,tuple(r["label"]))==tuple(r["label"])
 assert bank[i]["signature_witness_id"]=="tc:46"
 assert bank[i]["orbits_in_class"]==r["group"]
assert len(ann)==6
out=[]
for b in prev:
 if len(b)==1:
  assert b[0] not in ann
  out.append(b)
 else:
  assert set(b)==set(ann)
  for label in sorted(set(ann.values())):out.append([i for i in b if ann[i]==label])
assert len(out)==55 and sorted(i for b in out for i in b)==sorted(bank)
def verify(a):
 h={tuple(v[:2]):t for v,t in zip(P,a['heights'],strict=True)}
 assert len(a['triangles'])==49
 gaps=[]
 for tri in a['triangles']:
  r,s,t=map(tuple,tri)
  u,v=s[0]-r[0],s[1]-r[1]
  w,z=t[0]-r[0],t[1]-r[1]
  D=u*z-v*w
  assert abs(D)==1
  dx=D*(z*(h[s]-h[r])-v*(h[t]-h[r]))
  dy=D*(u*(h[t]-h[r])-w*(h[s]-h[r]))
  gaps.extend(h[p]-h[r]-dx*(p[0]-r[0])-dy*(p[1]-r[1]) for p in h if p not in(r,s,t))
 assert min(gaps)>=63
 return min(gaps)
margin=min(verify(r)for r in bank.values())
vectors=[]
for b in out:
 a=bank[b[0]]
 top=max(a['heights'])
 v=[hex((-1)**bit << (top-h))for bit,h in zip(a['phase'],a['heights'],strict=True)]
 assert all((int(z,16)<<h)==((-1)**bit<<top)for z,h,bit in zip(v,a["heights"],a["phase"],strict=True))
 vectors.append(dict(orbit=b[0],same_label_orbits=b,annulus=ann.get(b[0]),coefficients_hex=v))
Path('septic_55_integer_vectors.json').write_text(json.dumps(dict(exponents=P,representatives=vectors),indent=1)+'\n')
print('PASS',len(vectors),'integer septics, minimum height gap',margin)
print('Labels still containing several groups', [b for b in out if len(b)>1])
