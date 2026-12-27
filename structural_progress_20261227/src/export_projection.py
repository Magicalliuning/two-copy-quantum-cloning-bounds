"""Round projector coefficients and audit them in the unaveraged coordinates."""
from spin_leak import *
from pathlib import Path
import json
def encode(filename):
    d=np.load(filename);tag=Path(filename).stem
    scale=10**12
    kind=str(d['kind']);T=float(d['T']);c=float(d['c'])
    def rounded(M,pad=0):
        return np.rint((.5*(M+M.T)+pad*np.eye(len(M)))*scale).astype(np.int64)
    def restore(M):return np.array(M)/scale
    def check(M):return np.linalg.eigvalsh(restore(M))[0]
    pad=2e-9
    P,Q,L=[rounded(d[t],pad) for t in ('P','Q','L')]
    N=[rounded((t+F@t@F)/2,pad if kind=='spread' else 0) for t in d['N']]
    U=[rounded(t) for t in d['U']]
    for i,A in enumerate(N):
        # Roundoff can break reversal by one unit. Use an invariant rounding.
        ii=np.arange(64).reshape(8,8).T.ravel()
        N[i]=np.maximum(A,A[np.ix_(ii,ii)])
    t=int(np.ceil(T*1.e7)+1)*10**5
    print(tag,'target',t/scale,'min multiplier',min(check(A) for A in list([P,Q,L])+(N if kind=='spread' else [])),flush=True)
    coef=[int(round(float(d[k])*10**6)) if k in d else v for k,v in zip(('a','ev','em'),[1000000,0,0])]
    a,ev,em=np.array(coef)/1e6
    y=np.kron(I,restore(L))
    ell=restore(L).reshape(4,8,4,8).trace(axis1=0,axis2=2).ravel()
    sl=t/scale*np.outer(p,p)-.5*(np.outer(p,ell)+np.outer(ell,p))-shape(restore(P))
    sl-=.5*(a*G+(ev+2*em)/4)*(np.outer(p,b)+np.outer(b,p))
    f_r=sum(np.outer(V[i,j],V[j,i]) for i in range(2) for j in range(2))
    for j,sign in enumerate((1,-1)):
        Z=la.null_space(kill if j==0 else u0)
        def mb(A):return np.linalg.eigvalsh(Z.T@A@Z)[0]
        C=sl-sign*(a*f_r-em*np.outer(b,b)/8+shape(restore(Q)))
        M=restore(N[j]);U0=restore(U[j])
        C+=(c*y if kind=='flat' else -c*M+(U0@F+F@U0)/2)
        C=(C+C.T+F@(C+C.T)@F)/4
        print('side',sign,'min leakage',mb(y+M-U0),mb(y+M+U0),'slack',mb(C),flush=True)
    obj=dict(unit=scale,mode=kind,c=int(round(c*10**6)),T=t,P=P.tolist(),Q=Q.tolist(),L=L.tolist(),
        N=[t.tolist() for t in N],U=[t.tolist() for t in U],coef=coef)
    Path('checks/'+tag+'.json').write_text(json.dumps(obj,separators=(',',':'))+'\n')
if __name__=='__main__':
    for q in sys.argv[1:]:encode(q)

