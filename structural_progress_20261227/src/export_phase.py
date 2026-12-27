"""Serialize the spectral phase dual in full physical coordinates."""
from phase_dual import *
import json
unit=10**11
def roundm(A):
    return np.rint(A*unit).astype(np.int64)
def lift(file):
    z=np.load(file);freq=list(z['freq']);x=z['x']
    n,spec=design(freq,True);assert len(x)==n
    L=np.zeros((32,32))
    H={str(w0):{tag:np.zeros((64,64),complex) for tag in ['P','Q']} for w0 in [0]+freq}
    for typ,fq,real,im in spec:
        for j,(_,B,sl) in enumerate((real,im)):
            if sl is None or not len(B):continue
            A=(x[sl]@B.reshape(len(B),-1)).reshape(B.shape[1:])
            if typ=='L':L+=R5.T@A@R5
            else:
                if typ=='P':A=W.T@A@W
                H[str(fq)][typ]+=A*(1j if j else 1.)
    return L,H,x[0]
def gen(file,name,pad=1e-8):
    L,H,T=lift(file);L=(L+L.T)/2
    print(file,'T',T,'L eig',np.linalg.eigvalsh(L)[[0,-1]],flush=True)
    z0=np.load(file)
    coef=np.array(z0.get('coef',[1,0,0]))
    out={'unit':unit,'T':int(np.ceil(T*1e7)+1)*10**4,'L':roundm(L+pad*np.eye(32)).tolist(),'terms':[],'coef':np.rint(coef*1.e6).astype(np.int64).tolist()}
    for w0,mats in H.items():
        z={'freq':round(float(w0)*10**6)}
        for typ,K in mats.items():
            A=(K+K.conj().T)/2
            print('term',w0,typ,'eig range',np.linalg.eigvalsh(A)[[0,-1]],'rev',np.linalg.norm(F@A@F-A))
            A=(A+F@A@F)/2
            for h,M0 in zip(['r','i'],[A.real+pad*np.eye(64),A.imag]):
                z[typ+h]=roundm(M0).tolist()
        out['terms'].append(z)
    Path('checks/'+name+'.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':gen(sys.argv[1],sys.argv[2])

