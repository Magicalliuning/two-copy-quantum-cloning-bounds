"""Reject changes in normalization, PSD, frequency and the scalar bound.
Uses in-memory JSON and temporary files only inside the slot's TMPDIR.
"""
import json,copy
from pathlib import Path
from tempfile import TemporaryDirectory
from exact_phase import checks,Q
def test(name,modifier):
    z=copy.deepcopy(z0)
    modifier(z)
    path.write_text(json.dumps(z))
    try:checks(path,Q(3,2000000))
    except AssertionError:print('tamper rejected',name,flush=True)
    else:raise RuntimeError(name)
if __name__=='__main__':
    assert __debug__
    z0=json.loads(Path('checks/phase_final.json').read_text())
    with TemporaryDirectory() as folder:
        path=Path(folder)/'altered.json'
        test('T decreased by one',lambda z:z.update(T=z['T']-z['unit']))
        test('negative multiplier',lambda z:z['L'][0].__setitem__(0,-9))
        test('non-Hermitian phase',lambda z:z['terms'][1]['Qi'][0].__setitem__(0,1))
        test('out-of-range frequency',lambda z:z['terms'][1].update(freq=3000000))
        test('rescaled denominator',lambda z:z.update(unit=10**8))
    print('PASS all five spectral negative controls')

