import numpy as np,itertools as it
from scipy.optimize import minimize
from scipy.special import logsumexp
s=5.197042499290087;g=4/(s-1);k=2/s
# D = hit fixed, Z = miss fixed, P = hit<->miss, N = miss<->hit, H hit->hit cross, M miss->miss cross
chars='DZPNHM'
types=list(it.product(range(6),repeat=2))
def label(a):return ''.join(chars[i] for i in a)
def get(a,i):return 6*a[i]+a[1-i]
def arrays():
 C=[];T=[];V=[];labels=[]
 for a in types:
  for b in types:
   if (a,b)!=min((a,b),(b,a),(a[::-1],b[::-1]),(b[::-1],a[::-1])):continue
   labels.append(label(a)+','+label(b))
   c=0.;t=np.zeros(6);v=np.zeros(144)
   for i in [0,1]:
    j=i^(a[i]>=4)
    if i!=(j^(b[j]>=4)):continue
    x,y=sorted([a[i],b[j]])
    if (x,y)==(2,2):c+=k
    elif (x,y)==(3,3):c+=1/k
    elif x<=1 and y in (2,3):t[2*x+y-2]+=1
    else:c+=1
   for A,B in [(a,b),(b,a)]:
    for i in [0,1]:
     x=A[i]
     if x in (1,3,5):continue
     c+=g/2
     if x==0:v[get(B,i)]+=g/2
     elif x==2:v[36+get(B,1-i)]+=g/2
     else:v[72+get(B,1-i)]+=g/2
   C.append(c);T.append(t);V.append(v)
 return np.array(C),np.array(T),np.array(V),labels
C,T,V,names=arrays()
# D may lead to P or H. Feed D their max. Conversely set both directed factors equal to the reciprocal.
def probs(z):
 tt=np.exp(z[:2]);v=np.exp(z[2:])
 return C+T[:,::2][:,:2]@tt+T[:,1::2][:,:2]@(1/tt)+V[:,:36]@v+(V[:,36:72]+V[:,72:108])@(1/v)
def jac(z):
 tt=np.exp(z[:2]);v=np.exp(z[2:])
 return np.hstack([T[:,:4:2]*tt-T[:,1:4:2]/tt,V[:,:36]*v-(V[:,36:72]+V[:,72:108])/v])
def fit():
 z=np.zeros(38)
 for beta in [5,50,500,5000,1e5]:
  def cost(x):
   r=beta*(probs(x)-s); f=logsumexp(r)
   return f/beta,np.exp(r-f)@jac(x)
  q=minimize(cost,z,jac=True,method='BFGS',options={'maxiter':300,'gtol':1e-11})
  z=q.x
  print('beta',beta,'maxerr',max(probs(z))-s)
 q=minimize(lambda z: (z[-1],np.r_[np.zeros(38),1.]),np.r_[z,max(probs(z))],jac=True,method='SLSQP',constraints=[dict(type='ineq',fun=lambda x:x[-1]-probs(x[:-1]),jac=lambda x:np.c_[-jac(x[:-1]),np.ones(len(C))])],options={'maxiter':350,'ftol':1e-13})
 z=q.x[:-1]
 print(q.message,np.exp(z[:2]),np.exp(z[2:]).reshape(6,6))
 print('top',[(names[i],round(float(probs(z)[i]),10)) for i in np.argsort(-probs(z))[:25]])
 return z
if __name__=='__main__':fit()
