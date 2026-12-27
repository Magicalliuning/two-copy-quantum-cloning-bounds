"""Three rigorous support planes of (f,v,m0)."""
from exact_physical_dual import general,F,g
from port_certificate import lo,hi
from rank1 import number
assert __debug__
ad=F(399,1000);au=F(665,1000);am=F(1379,1000)
e=F(1,10**9)
def run(n,f,v,m,t):
    print('plane',n,'f coef',f,'v coef',v,'m coef',m,'lambda',t,'eps',e,flush=True)
    a=general(n,f,F(v),F(m),t,e)
    print('certified upper',a,flush=True)
    return a
vd=run('vhi',ad,1,0,F('3.03717560'))
vu=run('vlo',au,-1,0,F('2.58044638'))
mm=run('mhi',am,0,1,F('7.37375670'))
vl=au*lo-vu;vh=vd-ad*lo;mh=mm-am*lo
rl=lo-4*g*vh;rh=lo-4*(4/(hi-1))*vl
assert 4*(4/(hi-1))*au>1
print('at f>=s: v_l,v_h,m_h,r_l,r_h',*[number(q,12,d) for q,d in [(vl,False),(vh,True),(mh,True),(rl,False),(rh,True)]])
assert vl>F('.87558') and vh<F('.96356') and mh<F('.20704') and rl>F('1.52376') and rh<F('1.85913')
print('PASS all three rational support planes')
