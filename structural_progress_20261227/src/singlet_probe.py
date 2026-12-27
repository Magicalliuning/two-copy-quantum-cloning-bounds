"""Exploratory two-factor bound for a one-dimensional antisymmetric compression."""
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.sparse import csc_matrix
s=5.197042499290087
gamma=4/(s-1)
def vv(z):
    def val(y):
        return -.25*(np.sqrt(.5+y)+np.sqrt((1-z)*(1-y))+np.sqrt(z*y))**2
    o=minimize_scalar(val,bounds=(.25,.5),method='bounded',options={'xatol':1e-14})
    return -min(o.fun,val(.5),val(.25))
def probe(t):
    z=np.linspace(0,1,2001);v=np.array([vv(q) for q in z])
    a=t+z-gamma*v
    print('t',t,'minA',a.min(),'at',z[a.argmin()],'max F1r',max(2+4*(t-a+z*z)),flush=True)
    def R(q):
        return np.max(z[:,None]/(a[:,None]+q[None,:]),axis=0)
    for c in [.45,.475,.5,.525,.55]:
        print(' tilted',c,'low,high',np.max(gamma*v-c*z),np.max(gamma*v-(1-c)*(1-z)),flush=True)
    grid=np.geomspace(a.min(),1+t,800)
    lam=np.geomspace(.000001,100000,420)
    r0=R(grid);r1=R(lam)
    coeff=1/(grid[:,None]+lam[None,:])
    cost=2*r1
    ob=linprog(cost/r1,-coeff/r1, -r0,method='highs',options={'threads':1})
    assert ob.success,ob.message
    u=ob.x/r1
    print('upper',ob.fun,'nodes',list(zip(lam[u>1e-6],u[u>1e-6]))[:24],flush=True)
    print('meas',list(zip(grid[ob.ineqlin.marginals<-1e-6],-ob.ineqlin.marginals[ob.ineqlin.marginals<-1e-6]))[:24],flush=True)
    print('R',list(zip(grid[::80],r0[::80])),flush=True)
if __name__=='__main__':
    probe((s-2)/4)
    probe((s-2-.04)/4)
    probe(.795)

