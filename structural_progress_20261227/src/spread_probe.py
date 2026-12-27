"""Explore rational rectangles for the variance/covariance bound."""
import numpy as np
s=5.197042499290087;g=4/(s-1)
A,B=np.meshgrid(np.arange(.60,1.361,.01),np.arange(.0,1.201,.01))
i=A>B+.025;A=A[i];B=B[i]
def dual(t,w,cov=.317):
    c=4-3*A+2*B*t
    d=np.maximum(.04587,t*(1-t)-w)
    with np.errstate(divide='ignore',invalid='ignore'):
        j=(1/(A-B)-1/A)-(1/(c-B)-1/c)
        h=(2-t)/A+t/(c-B)+np.maximum(0,j)*d+B*np.sqrt(w)*cov
        f=np.where((c>B+.02)&(j<=2/g),2-4*d+2*g*h,100.)
    m=f.argmin()
    return f[m],int(round(A[m]*100)),int(round(B[m]*100))
def edge(t,w):
    d=max(.04587,t*(1-t)-w)
    vv=.75-t/4+np.sqrt(3*t*(2-t))/4
    return 2-4*d+4*g*min(vv,.95087)
def run():
    for w in [.01,.02,.03,.04,.05,.06,.07,.08,.09,.1,.12]:
        a=[]
        for i in range(201):
            t=i/100
            f,x,y=dual(t,w)
            u=edge(t,w);a.append((min(f,u),i,x,y,u))
        print('w',w,'worst',max(a),'counts',sum(q[0]>s for q in a),flush=True)
    for i in range(0,201,5):
        t=i/100;w=.04
        f,x,y=dual(t,w)
        print(f'{t:.2f} scalar {edge(t,w):.6f} dual {f:.6f} a{x} b{y}')
if __name__=='__main__':run()

