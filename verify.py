"""Replay the ten scientific checks. This is not the full-space Lean judge."""
import hashlib, os, subprocess, sys
from pathlib import Path
root=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Run with Python assertions enabled.')
manifest=root/'SHA256SUMS'
if manifest.is_file():
    for row in manifest.read_text(encoding='utf8').splitlines():
        hx,f=row.split('  ',1)
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==hx,f
    print('SHA256SUMS PASS',flush=True)
for d,names in [('submission',['model','sectors','dense_check','probe_scan','audit']),
                ('companion',['strip','exact','pair','checks','entropy'])]:
    for key in names:
        b=subprocess.check_output([sys.executable,'-I','-B',key+'.py'],cwd=root/d,
                    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        saved=(root/d/(key+'-output.txt')).read_text(encoding='utf-8-sig')
        assert saved.strip().splitlines()==b.decode('utf8').strip().splitlines(),key
        print('replay PASS',d,key,flush=True)
log=(root/'companion/lean-audit.txt').read_text(encoding='utf8')
assert log.count('depends on axioms: [propext, Classical.choice, Quot.sound]')==5
assert not any(t in log for t in ('sorryAx','warning:','error:'))
for name in ['Decode','Transfer','Gram','Sparse']:
    f=name+'.lean'
    raw=(root/'companion'/f).read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(raw).hexdigest()+'  '+f in log
print('Lean source hashes match the recorded audit. No recompilation in this script.',flush=True)
