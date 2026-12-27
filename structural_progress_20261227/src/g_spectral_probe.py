"""Finite probe only for an additional scalar G^2-G localizer."""
from commutator import solve,make_D,q,p,G
import phase_dual as ph
import numpy as np
from sys import argv
def trial(factor):
    # tr x^2 (G^2-G)=y-t+||[x,G]||^2/2.
    old=ph.f_v.copy()
    ph.f_v=old+factor/G*((np.outer(p,q)+np.outer(q,p))/2-make_D('G'))
    try:solve('probe','G',factor/2,passes=1,save=False)
    finally:ph.f_v=old
if __name__=='__main__':
    for val in argv[1:]:trial(float(val))
    print('PROBE FINISHED, no continuous or exact bound asserted')

