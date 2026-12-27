"""Upper bound on V-T in every finite dimension. Standard-library arithmetic."""
from exact_physical_dual import general,negtest,F
from port_certificate import lo
if not __debug__:raise RuntimeError('run without -O')
if __name__=='__main__':
    t=F('5.189087');e=F(1,10**8)
    upper=general('minus',lam=t,err=e,r_sign=-1)
    assert upper==F('5.18908732')<lo-F('0.00795')
    print('PASS -r+4*gamma*v <=',upper,'gap > 0.00795',flush=True)
    negtest(lambda:general('minus',lam=t,err=e,r_sign=1))
    negtest(lambda:general('minus',lam=F('5.18'),err=e,r_sign=-1))
    print('PASS wrong sign and wrong target rejected',flush=True)

