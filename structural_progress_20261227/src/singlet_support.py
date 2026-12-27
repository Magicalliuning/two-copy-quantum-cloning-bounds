"""Combine verified global and single-singlet supports using rational arithmetic."""
from fractions import Fraction as F
from port_certificate import lo
from phase_support import plane
from pathlib import Path
if not __debug__:raise RuntimeError('run without -O')
def run():
    s=lo; b=F('5.195')
    q=plane('mhi','3/1000000',F(3,2),0,1)
    text=Path('logs/exact_singlet.log').read_text()
    assert 'PASS' in text and '1039/200' in text
    t=F(1,20)
    a=(1-t*F(3,2))/(1-F(3,2*25))
    h=t-a/25
    assert a>0 and h>0 and a+F(3,2)*h==1 and a/25+h==t
    M=a*b+h*q
    print('nonnegative weights',a,h,'upper',M,'floor(1e12*gap)',int((s-M)*10**12),flush=True)
    assert M<F('5.19691') and s-M>F(1,8000)
    print('PASS f + m0 / 20 < 5.19691 < s - 1/8000 for the single-singlet cases')
if __name__=='__main__':run()

