import numpy as np
from scipy.optimize import differential_evolution as de
s=5.197042499290087;g=4/(s-1);k=2/s;b=(1-k)/(1+k)
def w(d):
    return (1-b*d)/(1+b*d)
def par(d,a):
    t=np.sqrt(.5*(1-d*d))*a
    z=np.sqrt(.5*max(0,1+d-t*t))
    return t,z,w(d)
def val(a,c):
    t,z,r=a; u,y,q=c
    return r+q+g*((t+y)**2+(u+z)**2)
def f(x):
    d,a,e,u=x
    return val(par(d,a),par(e,u))
def h(x):
    d,a,e,u=x
    t,z,r=par(d,a);t2,z2,r2=par(e,u)
    # asymmetric distribution of the t budget across the two endpoints
    p=par(d,1);q=par(e,1)
    t,z=p[:2];u1,y=q[:2]
    t*=.7071067811865475;u1*=.7071067811865475
    return val((t,z,1),(u1,y,1))
if __name__=='__main__':
    for func in (f,h):
        for i in range(4):
            bds=[(-1,1),(0,1),(-1,1),(0,1)]
            if i==1:bds[0]=(-1,-.5)
            elif i==2:bds[0]=(.5,1)
            elif i==3:bds[0]=(-.5,.5)
            a=de(lambda x:-func(x),bds,seed=53+i,tol=1e-10,maxiter=250,popsize=9)
            print(func.__name__,a.x,-a.fun,-a.fun-s,flush=True)
