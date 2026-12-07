"""[Interval certificate] Run the baseline verifier after each isolated change."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

def stage(source, dest):
    dest.mkdir()
    for p in source.iterdir():
        if p.is_file():
            shutil.copyfile(p,dest/p.name)

# Every entry names both a mathematical change and its expected rejected assertion.
CASES = (
    ('four-variable equation','four_core.py','+2*m(bs[i],cs[i])','+3*m(bs[i],cs[i])','central leaf count mismatch'),
    ('outer radius 1/16','four_core.py','OUTER_RADIUS = CORE_RADIUS','OUTER_RADIUS = Fraction(1,16)','handoff exceeds certified central box'),
    ('local radius 1/16','local_box.py','INNER_RADIUS = CORE_RADIUS','INNER_RADIUS = F(1,16)','central Jacobian enclosure exceeds requested bound'),
    ('local row-sum threshold','local_box.py','LIMIT = F(1)','LIMIT = F(3,20)','central Jacobian enclosure exceeds requested bound'),
    ('sixteen-message height','sixteen.py','CAP=25*UNIT//64','CAP=25*UNIT//64 + F(UNIT,100000)','central solution in retained box violates claimed lower bound'),
    ('cycle budget factor','lattice.py','BUDGET_SCALE = R(1)','BUDGET_SCALE = R(1000001,1000000)','cycle-to-lattice budget mismatch'),
)

def main():
    source=Path(__file__).absolute().parent/'checks'
    for name,script,old,shifted,expected in CASES:
        with tempfile.TemporaryDirectory() as tmp:
            work=Path(tmp)/'checks'
            stage(source,work)
            target=work/script
            text=target.read_text()
            assert text.count(old)==1, 'ambiguous mutation location'
            target.write_text(text.replace(old,shifted,1))
            result=subprocess.run([sys.executable,'-B',str(target)],cwd=work,
                env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',TMPDIR=tmp),capture_output=True,text=True)
            lines=result.stderr.rstrip().splitlines()
            if result.returncode!=1 or not lines or not lines[-1].startswith('AssertionError: '+expected):
                raise RuntimeError(f'{name}: expected assertion {expected!r}, exit {result.returncode}, stderr {result.stderr}')
            print('[Expected rejection]',name,'|',lines[-1],flush=True)

if __name__=='__main__':
    if not __debug__: raise ValueError('Enable assertions.')
    main()
