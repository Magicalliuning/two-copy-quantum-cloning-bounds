"""Negative controls on the multi-frequency proof inputs; no solver."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
from exact_phase import _load_json_strict, checks
from hashlib import sha256
import sys,json
if not __debug__:raise RuntimeError('assertions required')
def main(name,eps):
    path=Path('checks/phase_'+name+'_refined.json')
    z=_load_json_strict(path)
    assert [t['freq'] for t in z['terms']]=={'two':[0,780000,1670000],'three':[0,550000,1120000,1940000]}[name]
    assert z['coef']==[10**6,0,0] and z['unit']==10**11
    B=Q(z['T'],z['unit'])+8*Q(eps)
    assert Q('5.1971')<B<Q('5.2149142')
    print(name,'sha256',sha256(path.read_bytes()).hexdigest(),'rational upper',B,'1e7-scaled exact',B*10**7,flush=True)
    with TemporaryDirectory() as folder:
        file=Path(folder)/'invalid.json'
        def reject(label,change=None,raw=None):
            w=deepcopy(z)
            if change:change(w)
            file.write_text(raw if raw is not None else json.dumps(w))
            try:checks(file,Q(eps))
            except (AssertionError,ValueError,ArithmeticError):
                print('tamper rejected',label,flush=True)
                return
            raise RuntimeError('accepted: '+label)
        reject('lower target',lambda d:d.update(T=d['T']-d['unit']))
        reject('nonpositive last multiplier',lambda d:d['terms'][-1]['Pr'][0].__setitem__(0,-1))
        reject('skew imaginary diagonal',lambda d:d['terms'][-1]['Qi'][3].__setitem__(3,1))
        reject('excessive last frequency',lambda d:d['terms'][-1].update(freq=2000001))
        reject('wrong scale',lambda d:d.update(unit=10**10))
        reject('duplicate target',raw='{"T":1,'+path.read_text()[1:])
        reject('floating target',raw=path.read_text().replace('"T":'+str(z['T']),'"T":'+str(z['T'])+'.0',1))
    print('PASS seven negative controls for '+name,flush=True)
if __name__=='__main__':main(*sys.argv[1:])
