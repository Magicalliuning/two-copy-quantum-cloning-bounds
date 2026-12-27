"""Two-output block trace inequalities in a basis of the physical bits.
The optimizer only helps choose scalar Cauchy weights, not used in exact verification.
"""
from control_dual import sdp,G,S
import numpy as np
from itertools import combinations_with_replacement
ij=list(combinations_with_replacement(range(4),2))
def unpack(x):
    a=np.zeros((4,4))
    for v,(i,j) in zip(x,ij):a[i,j]=a[j,i]=v
    return a
def dual(x,psd=False,debug=False):
    m=unpack(x[:10]);n=unpack(x[10:20]);p=[0,2,1,3]
    out=[]
    def zero(z):return [np.array([[z]]),np.array([[-z]])]
    out+=zero(m.sum()-1)
    for u in m.sum(axis=1)-n.sum(axis=1):out+=zero(u)
    if psd:out+=[m+n,m-n]
    h=0
    for i,(a,b) in enumerate(ij):
        out.append(np.array([[n[a,b]]]))
        out.append(np.array([[m[a,b],x[20+i]],[x[20+i],m[p[a],p[b]]]]))
        h+=(1+(a!=b))*x[20+i]
    for a in range(4):
        out.append(np.array([[m[0,a],x[30+a]],[x[30+a],n[1,a]]]))
        out.append(np.array([[n[0,a],x[34+a]],[x[34+a],m[1,a]]]))
    out+=zero(sum(x[30:34])-sum(x[34:38]))
    f=2*(h+G*(sum(m[0])+sum(m[1])+2*sum(x[30:34])))
    out+=zero(x[-1]+f)
    if debug:print('M',m,'N',n,'trans',x[30:38],'r',2*h,'f',f,'delta',f-S)
    return out
if __name__=='__main__':
    np.set_printoptions(suppress=True,precision=8)
    for p in [False,True]:
        x=sdp(lambda z:dual(z,p),39,np.eye(39)[-1])
        dual(x,p,True)
