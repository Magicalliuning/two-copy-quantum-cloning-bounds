import numpy as np
m=4;n=8
s=5.197042499290087;g=4/(s-1)
A=np.eye(8)[:,[0,5,1,3,4,2,6,7]]
S=np.eye(8).reshape(2,2,2,8).swapaxes(0,1).reshape(8,8)
K=(A[:4,:4]+A[4:,4:])/2;E=K.T@K
R=(A.T@S@A).reshape(2,m,2,m).swapaxes(1,2).reshape(4,m,m)
L=sum(np.kron(r,r.T) for r in R)+2*g*(np.kron(E,np.eye(m))+np.kron(np.eye(m),E))
D,U=np.linalg.eigh(L)
X=U[:,-1].reshape(m,m)
T=(A[2:4]-A[4:6])/np.sqrt(2)
print('K,E,R=',K,E,R,sep='\n')
print('Ltop',D,'X',X,'DX',np.linalg.eigvalsh(X), 'T',T,'D=',T[:,:4].T@T[:,:4]+T[:,4:].T@T[:,4:],sep='\n')
print('v,r=', np.linalg.norm(K@X)**2,s-4*g*np.linalg.norm(K@X)**2)
print('L on diag',L[::5,::5])
