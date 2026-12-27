"""Compare the lifted slack with its physical contractions term by term."""
import exact_k2 as ex, json
from rank_cover import *
import scipy.linalg as sla
def collect(path):
    vals=json.load(open(path))['certs'][0]
    mm=[]
    def check(M,label):
        M=np.array(M,dtype='d');y=M if label=='multiplier' else M/(4*ex.den)
        if label.startswith('rank'):print(label,np.linalg.eigvalsh(y)[:10])
        mm.append(y)
        return 0
    old=ex.connected;ex.connected=check
    ex.create(vals);ex.connected=old
    return mm,vals
def diag(file):
    mm,data=collect(file)
    y=data['scalar']/unit0;l=data['left']/1000;h=data['right']/1000
    P,Q,*C=[z/unit0 for z in mm[:6]]
    adj=(P.reshape(2,2,8,8,2,2,8,8).transpose(0,4,2,6,1,5,3,7)+
         Q.reshape(2,2,8,8,2,2,8,8).transpose(4,0,6,2,1,5,3,7)).reshape(256,256)
    a=loadpair()
    u,v,w,r0,r1,v0,v1,c,y0,y1,f=a.q
    b=data['target']/unit0
    def lin(z):
        m,T=expandpair(z);u,v,w,r0,r1,v0,v1,c,y0,y1,f=par(T)
        A=T.transpose(0,2,1,3).reshape(256,256)
        bonus=0
        for j,k in enumerate([0,3]):
            t=[(p@T[t0,k]).reshape(8,8) for t0 in [0,3]]
            bonus+=np.sum(C[j*2]*(t[1]-l*t[0]))+np.sum(C[j*2+1]*(h*t[0]-t[1]))
        vv=b*(u+v)-f-np.sum(adj*A)-bonus-y*((l+h)*w-v-l*h*u)
        return vv
    def symm(A):return (A+A.T)*.5
    # Evaluate exact checker matrix before coordinate restriction.
    old=ex.subspaces
    ex.subspaces=[[[(i,1)] for i in range(256)]]
    hmat=collect(file)[0][-1];ex.subspaces=old
    def project(mat):
        B=mat.reshape(4,64,4,64).transpose(0,2,1,3)
        C=(R0@B.reshape(4,-1)).reshape(4,4,64,64)
        C=(R0@C.swapaxes(0,1).reshape(4,-1)).reshape(4,4,64,64).swapaxes(0,1)
        result=[]
        for d,j,spec in blocks:
            v=np.zeros((d,d))
            for a,b,i,X in spec:
                for l,r,k,Y in spec:v[a:b,l:r]=sum(x.T@C[i,k]@y for x,y in zip(X,Y))
            result.append(v)
        return result
    obj=project(hmat)
    for n,X in enumerate(obj):
        print(n,'min',np.linalg.eigvalsh(X)[0])
    for i in (0,2,32,80,101,141,169,222,238,260,270):
        xx=np.eye(len(vs))[i];q,i0,j=vs[i]
        print(i,lin(xx),obj[q][i0,j]*(1+(i0!=j)))
    # Check rotational symmetry on the unreduced real slack.
    W0=kron(np.eye(4),W);m0=kron(np.eye(4),M)
    D=W0@hmat@W0.T
    print('ladder commutator',np.linalg.norm(D@m0-m0@D))
    print('flip norm',np.linalg.norm(hmat-hmat[np.ix_(ex.J,ex.J)]))
    for r0,Q0 in enumerate([P,Q]):
        if not r0:Q0=W0@Q0@W0.T
        print('aux commutator',r0,np.linalg.norm(Q0@m0-m0@Q0))
unit0=10**12
if __name__=='__main__':diag(sys.argv[1])

