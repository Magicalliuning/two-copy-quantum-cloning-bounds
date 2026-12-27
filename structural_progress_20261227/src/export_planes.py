from export_physical_dual import *
def plane(name):
    sol=np.load('checks/plane_'+name+'.npz')
    z=sol['dual'][1:];a,cv,cm=sol['pars']
    start=0
    def get(n):
        nonlocal start
        i,j=np.tril_indices(n);L=np.zeros((n,n))
        L[i,j]=L[j,i]=z[start:start+len(i)]/np.where(i==j,1.,np.sqrt(2))
        start+=len(i);return L
    for d,_,_ in raw:get(d)
    PH=np.zeros((64,64));PQ=np.zeros_like(PH)
    for j in range(4):
        for sgn in [-1,1]:
            A=restrict(j,sgn)
            if not A.shape[1]:continue
            for Q0 in (PH,PQ):
                Z=get(A.shape[1])
                Q0+=sum(U@Z@U.T for U in chain(A,j))/(2*j+1)
    assert start==len(z)
    lam=float(sol['dual'][0])
    mat=roundmat(W.T@PH@W,pad=2e-9);z0=roundmat(PQ,pad=2e-9)
    h=(a*G+(cv+2*cm)/4)*(np.outer(p,b)+np.outer(b,p))/2
    q=a*sum(np.outer(V[i,j],V[j,i]) for i in range(2) for j in range(2))-cm*np.outer(b,b)/8
    print(name,'coeff',a,cv,cm,'lam',lam,'min eigs',np.linalg.eigvalsh(mat/unit)[0],np.linalg.eigvalsh(z0/unit)[0])
    for sign in (1,-1):
        U=la.null_space(kill if sign==1 else np.vstack([kill,p]))
        L=lam*np.outer(p,p)-h-shape(mat/unit)-sign*(q+shape(z0/unit))
        L=(L+F@L@F)/2
        print('sign',sign,'min',np.linalg.eigvalsh(U.T@L@U)[0])
    Path('checks/'+name+'_dual.json').write_text(json.dumps(dict(unit=unit,PH=mat.tolist(),PQ=z0.tolist()))+'\n')
if __name__=='__main__':
    for n in ['vhi','vlo','mhi']:plane(n)
