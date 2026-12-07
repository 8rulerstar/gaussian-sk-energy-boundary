"""[Interval certificate] Read immutable sources and write only to temporary staging."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
from mutation_check import stage

def main():
    base=Path(__file__).absolute().parent
    with tempfile.TemporaryDirectory() as raw:
        tmp=Path(raw)
        checks=tmp/'checks'
        stage(base/'checks',checks)
        env=dict(os.environ,TMPDIR=raw,PYTHONDONTWRITEBYTECODE='1')
        for name in ('one_spin.py','four_core.py','local_box.py','sixteen.py','lattice.py'):
            print('[Baseline]',name,flush=True)
            subprocess.run([sys.executable,'-B',str(checks/name)],cwd=tmp,env=env,check=True)
        print('[Mutation checks]',flush=True)
        subprocess.run([sys.executable,'-B',str(base/'mutation_check.py')],cwd=tmp,env=env,check=True)
        print('[Interval certificate] all baseline checks and six expected rejections passed',flush=True)

if __name__=='__main__':
    if not __debug__: raise ValueError('Enable assertions.')
    main()
