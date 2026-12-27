from rank1 import bounds
import numpy as np
from full_space import Full,swap_rows,S,G
from adversary import complete,joint
tl,th,fl,fh=bounds();t=float((tl+th)/2)
a=G/(4*(t-1))
z=np.array([1.,0,0,1])/np.sqrt(2)
A=np.kron(np.eye(2),z[:,None]);Q=swap_rows(8)
B=(A+Q@A)*np.sqrt((1+a)/6)+(A-Q@A)*np.sqrt((1-a)/2)
assert np.linalg.norm(B.T@B-np.eye(2))<1e-13
B,X=complete(B,np.ones((1,1)));C=Q@B
m=Full((B,C,C,B));d,col=m.metrics(X,X)
print('rank1 example',d)
print('physical score',m.power(col,explicit=True))
assert abs(d['f']-float(fl))<1e-12
print('PASS construction')
