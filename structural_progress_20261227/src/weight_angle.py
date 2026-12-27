"""Continuous spin-direction test at a single pair of ports.
Numerical grid is used only for discovery. No word-algebra data.
"""
import numpy as np
from math import sqrt
s=5.197042499290087;g=4/(s-1);k=2/s;B=(1-k)/(2*sqrt(k))
def samp(N=120,M=12,K=12):
    d=np.linspace(-1,1,N+1)[:,None,None]
    r=np.linspace(0,1,M+1)[None,:,None]
    a=np.linspace(0,1.5707963267948966,K+1)[None,None,:]
    t=np.sqrt(.5*(1-d*d))*r*np.cos(a)
    w=np.sqrt(.5*(1-d*d))*r*np.sin(a)
    z=np.sqrt(.5*np.maximum(0,1+d-t*t-w*w))
    l=np.minimum(1,d*d+(t+w)**2)
    d=np.broadcast_to(d,t.shape)
    f=(np.sqrt(1+B**2*l)-B*d)**2
    return np.column_stack([x.ravel() for x in (d,t,w,z,l,f)])
def analyze():
    A=samp(100,10,15);d,t,w,z,l,f=A.T
    def worst(y):
        u=y.argmax();return y[u],A[u]
    print('pair-CS',worst(f+2*g*(t*t+z*z)-s/2))
    print('pair-self',worst(f+g*(t+z)**2-s/2))
    a=np.linspace(0,np.pi/2,301)
    fixed=np.stack([np.cos(a),np.sin(a)/np.sqrt(2)])
    def calc(t2,z2,f2):
        return f+f2+g*((t2+z)**2+(t+z2)**2)-s
    errors=np.stack([calc(ta,za,1) for ta,za in fixed.T])
    i,j=np.unravel_index(errors.argmax(),errors.shape)
    print('fixed',errors[i,j],A[j],fixed[:,i])
    for d0,d1 in [(-.99,-.6),(-.6,-.2),(-.2,.2),(.2,.6),(.6,.99)]:
        i=np.flatnonzero((d>=d0)&(d<=d1))
        m,n=np.unravel_index(errors[:,i].argmax(),(errors.shape[0],len(i)))
        print('fixed rng',errors[m,i[n]],A[i[n]],fixed[:,m])
    A=samp(40,7,10);d,t,w,z,l,f=A.T
    mx=-100
    for j in range(len(A)):
        b=calc(t[j],z[j],f[j]);i=b.argmax()
        if b[i]>mx:mx=b[i];best=(i,j)
    print('pair-pair',mx,A[list(best)])
if __name__=='__main__':analyze()
