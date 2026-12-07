"""[Proof] Replay from an immutable source root and verify unchanged file digests."""
from pathlib import Path
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from mutation_check import stage

def fingerprint(root):
    return {str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in root.rglob('*') if p.is_file()}

def run():
    source=Path(__file__).absolute().parent
    with tempfile.TemporaryDirectory() as raw:
        tmp=Path(raw)
        root=tmp/'source'
        root.mkdir()
        for name in ('replay.py','mutation_check.py'):
            shutil.copyfile(source/name,root/name)
        stage(source/'checks',root/'checks')
        before=fingerprint(root)
        for p in root.rglob('*'):
            p.chmod(0o555 if p.is_dir() else 0o444)
        root.chmod(0o555)
        writable=tmp/'scratch'
        writable.mkdir()
        try:
            env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',TMPDIR=str(writable))
            subprocess.run([sys.executable,'-B',str(root/'replay.py')],cwd=root,env=env,check=True)
            assert before==fingerprint(root),'source digests changed'
            assert sorted(root.iterdir())==sorted([root/'replay.py',root/'mutation_check.py',root/'checks'])
            assert list(writable.iterdir())==[], 'temporary replay data left behind'
            print('[Proof] read-only root and checks directory 0555; files 0444; external writable staging cleaned; all input digests unchanged')
        finally:
            root.chmod(0o755)
            (root/'checks').chmod(0o755)

if __name__=='__main__':
    if not __debug__: raise ValueError('Enable assertions.')
    run()
