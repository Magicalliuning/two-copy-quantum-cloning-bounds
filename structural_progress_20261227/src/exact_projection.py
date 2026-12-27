"""Verify physical projection bounds. All inequalities in original coordinates.
The files are integer tables. Changing any estimate requires a fresh check.
"""
from exact_physical_dual import *
import sys
def _load_json_strict(path):
    def _no_dup(pairs):
        d={}
        for k,v in pairs:
            if k in d: raise ValueError(f'duplicate JSON key: {k!r}')
            d[k]=v
        return d
    def _no_float(s): raise ValueError(f'unexpected JSON float: {s!r}')
    def _no_const(s): raise ValueError(f'unexpected JSON constant: {s!r}')
    return json.loads(Path(path).read_text(encoding='utf-8'),object_pairs_hook=_no_dup,parse_float=_no_float,parse_constant=_no_const)
L0=[[] for _ in range(4)]
S0=[[] for _ in range(4)]
bb=[0]*64
for i,j in product(range(2),repeat=2):
    for u in range(4):
        L0[2*i+j].append(8*(4*i+u)+4*j+u)
        S0[2*i+j].append(8*(4*i+u)+4*j+2*(u%2)+u//2)
    for q in range(2):bb[8*(4*i+2*(1-i)+q)+4*j+2*(1-j)+q]=(-1)**(i+j)
L0=[[int(i in v) for i in range(64)] for v in L0]
S0=[[int(i in v) for i in range(64)] for v in S0]
p0=add(L0[0],L0[3])
flip=[(i%8)*8+i//8 for i in range(64)]
def basis(j):
    return sparse_basis([L0[1],L0[2]]+([add(L0[0],L0[3],-1)] if j==0 else [L0[0],L0[3]]))
def restrict(B,H):
    S=[[(i,t) for i,t in enumerate(v) if t] for v in B]
    return [[sum(x*y*H[i][j] for i,x in a for j,y in b) for b in S] for a in S]
def verify(file,tamper=False,err=F(1,10**7)):
    data=_load_json_strict(file)
    P,Q,L,N,U=[data[k] for k in ['P','Q','L','N','U']]
    unit=data['unit'];assert unit==10**12
    mode=data['mode'];assert mode in ('flat','free','spread')
    assert type(data['T'])==type(data['c'])==int
    T=F(data['T'],unit);c=F(data['c'],10**6)
    a,ev,em=[F(t,10**6) for t in data['coef']]
    assert a>0
    if mode=='spread':assert c>=1
    elif mode=='flat':assert 0<c<=1
    else:assert c==1
    verify_matrix(P,64);verify_matrix(Q,64);verify_matrix(L,32)
    for q in [P,Q,L]:pd(q,'external',True)
    P,Q=reshape(P,8),reshape(Q,8)
    ell=[sum(L[8*t+i][8*t+j] for t in range(4)) for i,j in product(range(8),repeat=2)]
    Y=[[L[i%32][j%32] if i//32==j//32 else 0 for j in range(64)] for i in range(64)]
    assert len(N)==len(U)==2
    for j,sig in enumerate((1,-1)):
        C=N[j];V=U[j];verify_matrix(C,64);verify_matrix(V,64)
        if mode=='spread':
            assert C==[[C[i][v] for v in flip] for i in flip]
            pd(C,'spread',True)
        else:assert not any(t for row in C for t in row)
        B=basis(j)
        if mode!='flat':
            for sign in [-1,1]:
                A=plus(plus(Y,C),V,sign)
                pd(restrict(B,A),'projector multiplier '+str((j,sign)),True)
        def entry(i,k,t):
            pp=p0[i]*p0[k]
            f_v=p0[i]*bb[k]+p0[k]*bb[i]
            f_r=sum(S0[m][i]*S0[m//2+2*(m%2)][k] for m in range(4))
            z=t*pp/4-(a*g+(ev+2*em)/4)*f_v/4-sig*(a*f_r-em*bb[i]*bb[k]/8)
            z-=F(4*(P[i][k]+sig*Q[i][k])+p0[i]*ell[k]+ell[i]*p0[k],4*unit)
            if mode=='flat':z+=c*Y[i][k]/unit
            else:z+=F(V[i][flip[k]],unit)-c*C[i][k]/unit
            return z+err*(i==k)
        def check(t):
            A=[[entry(i,k,t) for k in range(64)] for i in range(64)]
            R=[[A[i][k]+A[k][i]+A[flip[i]][flip[k]]+A[flip[k]][flip[i]] for k in range(64)] for i in range(64)]
            pd(restrict(B,R),'physical slack '+str(sig),True)
        check(T)
        if tamper and j==0:
            negtest(lambda:check(T-1))
            bad=[r[:] for r in Y];bad[0][0]=-10**12
            negtest(lambda:pd(bad,'bad multiplier',True))
    val=T+8*err
    print(file,'mode',mode,'factor',c,'f,v,m0',a,ev,em,'T',T,'bound',val,'ceiling in 1e7',-((-val*10**7).__floor__()),flush=True)
    return mode,c,(a,ev,em),val
if __name__=='__main__':
    if not __debug__: raise RuntimeError('run without -O')
    for n,file in enumerate(sys.argv[1:] or ['checks/proj_flat1.json','checks/proj_free.json']):
        verify(file,n==0)
    print('PASS integer original-coordinate physical output projector checks')

