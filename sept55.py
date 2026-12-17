"""Replay the finite data, including the primary earlier proofs.
Run python sept55.py from an extracted copy. Python 3.11+, standard library.
"""
from pathlib import Path
import os,hashlib,zipfile,sys,subprocess,json,tempfile,concurrent.futures
if not __debug__:raise RuntimeError("Enable assertions")
if sys.version_info < (3,11):raise RuntimeError("Use Python 3.11 or later")
base=Path(__file__).resolve().parent
def run(s,folder=base):
 env={**os.environ,'PYTHONUTF8':'1','PYTHONDONTWRITEBYTECODE':'1'}
 env.pop('PYTHONOPTIMIZE',None)
 p=subprocess.run([sys.executable,'-B',*s.split()],cwd=folder,capture_output=True,encoding='utf8',env=env)
 if p.returncode:raise RuntimeError(s+'\n'+p.stdout+'\n'+p.stderr)
 return '$ python '+s+'\n'+p.stdout+p.stderr+'\n[exit 0]\n'
def verify_hashes():
 for ln in (base/'SHA256SUMS.txt').read_text().splitlines():
  expected,path=ln.split('  ')
  assert hashlib.sha256((base/path).read_bytes()).hexdigest()==expected,path
 print("Verified package file hashes",flush=True)
def lower():
 with tempfile.TemporaryDirectory() as dest, zipfile.ZipFile(base/'septic_lower55_certificate_20261214.zip') as z:
  t=Path(dest)
  z.extractall(t/'55')
  with zipfile.ZipFile(t/'55'/'septic_lower53_certificate_20261214.zip') as w:
   w.extractall(t/'53')
   f='input/tcurve_class_representatives.json'
   assert z.read(f)==w.read(f)==(base/f).read_bytes()
  report=run('replay53.py',t/'53')
  for c in ('q47_annulus.py','q47_subset_check.py','q47_vectors.py'):
   report+=run(c,t/'55')
  for f in ('q47_annulus.json','septic_55_integer_vectors.json'):
   assert json.loads(z.read(f))==json.loads((t/'55'/f).read_bytes())
   report+='PASS regenerated '+f+'\n'
  return report
def main():
 verify_hashes()
 d='stage1_20261207e/out/'
 c=['input/verify_connections.py input/tcurve_connections.json input/tcurve_signature_witnesses.json --census',
    d+'verify_all_tcurves.py '+d+'tcurve_connections_all.json '+d+'tcurve_signature_witnesses.json --census',
    'input/verify_excursions.py input/tcurve_connections.json input/tcurve_excursions.json input/tcurve_signature_witnesses.json',
    d+'verify_local_reduction.py local_reductions.json',
    'audit_stage1e_midpoint_walls.py']
 c+='q49strip.py q49surgery.py q49outer.py q50rows.py q50net.py q50audit_integer.py q50count.py q50vectors.py audit_short_second_merger_faces.py q51p_verify.py q51a_audit.py q51net.py q51d_surgery.py q51p_faces.py'.split()
 with concurrent.futures.ThreadPoolExecutor(3) as ex:
  tasks=[ex.submit(run,s)for s in c]
  tasks.append(ex.submit(lower))
  for t in tasks:print(t.result(),flush=True)
 print(run('q51count.py'))
 print("PASS finite replay. Read the geometric proofs before using the count.")
if __name__=='__main__':main()
