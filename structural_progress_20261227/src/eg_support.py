"""Joint spectral consequences. The underlying inequality is certified
in exact_localizer.py for loc_eg25.json with epsilon = 1/100000."""
from localizer_support import norm_bound,floor,ceil,unit,_load_json_strict,lo,Q
from itertools import product
if not __debug__:raise RuntimeError('run without -O')
def main():
    z=_load_json_strict('checks/loc_eg25.json')
    assert z['ineq']==[2500000,-1000000,-2000000]==z['more'] and z['unit']==unit
    assert z['coef']==[10**6,0,0]
    T=Q(z['T'],unit)+8*Q(1,10**5)
    assert T==Q(51959663,10**7)<lo
    # Verify the overlap of two 8 by 2 singlet embeddings before /sqrt(2).
    U=[[(1-2*i)*int(j==1-i and k==a) for a in range(2)] for i,j,k in product(range(2),repeat=3)]
    V=[[(1-2*j)*int(k==1-j and i==a) for a in range(2)] for i,j,k in product(range(2),repeat=3)]
    for X,Y,w in [(U,U,2),(V,V,2),(U,V,-1)]:
        for i,j in product(range(2),repeat=2):assert sum(a[i]*b[j] for a,b in zip(X,Y))==w*(i==j)
    A,B=(norm_bound(z['loc'][i:i+4]) for i in (0,4))
    d=(lo-T)/(2*(A+B));assert d>0
    print('eg25 norm upper',ceil(A,11),ceil(B,11),'T',T)
    print('PASS combined singlet bound 3; weighted excess >',floor(d,10),'mass >',floor(2*d,10),'maximum >',floor(Q(5,2)+d,10))
if __name__=='__main__':main()
