"""Sharp rank-one scalar optimization; rational isolation, no floating point."""
from fractions import Fraction as F
from port_certificate import lo,hi
gl,gh=4/(hi-1),4/(lo-1)
def at(t,g):
    return (t-1)**2*(4*t*t-g*g)-g*g*(2*t-1)/4
def bisect(g):
    a,b=F(1),F(3,2)
    for _ in range(105):
        m=(a+b)/2
        if at(m,g)>0:b=m
        else:a=m
    assert at(a,g)<0<at(b,g)
    return a,b
def number(x,dp=22,upper=False):
    n=(x*10**dp).__floor__()+int(upper)
    return str(n//10**dp)+'.'+str(n%10**dp).zfill(dp)
def bounds():
    tl=bisect(gl)[0];th=bisect(gh)[1]
    assert 1<tl<th<1+gh/2
    def dual(g,t,d):return 2*(g+t+(g*g/16)*(1/(d-1)+3/d))
    fl=dual(gl,tl,th);fh=dual(gh,th,tl)
    for name,a,b in [('s',lo,hi),('gamma',gl,gh),('t_half',tl,th),('a_half',gl/(4*(th-1)),gh/(4*(tl-1))),('f_rank_one',fl,fh),('strict_gap',lo-fh,hi-fl)]:
        print(name,number(a),'< x <',number(b,upper=True))
    assert fh<lo-F(6,100)
    print('PASS rank-one maximum below s by > 6/100')
    return tl,th,fl,fh
if __name__=='__main__':bounds()
