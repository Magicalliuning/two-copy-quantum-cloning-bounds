"""Rational one-variable checks for the unsigned singlet, commutator and
transmission exclusions. All numbers are exact Fractions. No floating point.
"""
from fractions import Fraction as F
from port_certificate import lo,hi
from rank1 import number
g=4/(lo-1)
def gap(label,value,want):
    residual=lo-value
    print(label,'s-f >',number(residual,15),'required >',want)
    assert residual>want>0
def line(a,d,all_inputs):
    c=4-3*a;b=a-c;w=1/c-1/a
    assert 0<c<a
    l=3*a*b*c/16 if all_inputs else F(0)
    assert 0<=l<1
    v=(1/a+w*d)/(1-l)
    return 2-4*d+4*g*v
def parabola(a,u,verbose=True):
    # g_a(t) = (c+2 b y)/(ac+b^2 y), y=t(1-t).
    # (s-2-u+8y) (ac+b^2 y) - 4 gamma (c+2by) > 0 globally in y.
    b=4*(a-1);c=4-3*a
    A=8*b*b
    B=(lo-2-u)*b*b+8*a*c-8*g*b
    C=(lo-2-u)*a*c-4*g*c
    if verbose:print('PPT diagonal quadratic, slack',u,'min after clearing denominator >',number(C-B*B/(4*A),15))
    assert A>0 and 4*A*C>B*B
    return 2*g*(b/2)*(1/(c*c)+1/(a*a))-2
def main():
    if not __debug__: raise RuntimeError('run without -O')
    assert 0<g<1
    for d in (F(0),F(56,10000)):
        gap('all inputs d='+str(d),line(F(1294,1000),d,True),F(58,100000))
    for a,ends,sl in [(F(1235,1000),(F(0),F(18,1000)),F(5,1000)),
                      (F(109,100),(F(1325,10000),F(1)),F(1,1000))]:
        for d in ends:gap('PPT d='+str(d),line(a,d,False),sl)
    # v>=440/441, sqrt(1-v)<=1/21, so r<=v+8/21.
    gap('near perfect transmission (first bound)',1+4*g+F(8,21),F(38,10000))
    # v>=440/441 => sqrt(1-v)<=1/21. Improve using the negative linear term.
    # 1+4g+8x-(1+4g)x^2 is increasing on [0,1/20.25].
    x=F(4,81)
    assert 8-2*(1+4*g)*x>0
    gap('near perfect transmission sharpened v>=1-(4/81)^2',(1+4*g)*(1-x*x)+8*x,F(1,1000))
    a=F(6,5)
    k=parabola(a,F(15,1000))
    print('commutator coefficient <',number(k,15,True))
    assert 0<k<F(33,10)
    # Negative partial transpose is permitted at known operator norm cost.
    assert F(15,1000)-F(33,10)*F(1,20)**2-2*g*F(4,5)*F(1,250)>F(6,10000)
    for name,fun in [('quadratic at 0.02',lambda:parabola(a,F(2,100),False)),
                     ('all-input line extended',lambda:gap('tamper',line(F(1294,1000),F(6,1000),True),F(1,10000)))]:
        try:fun()
        except AssertionError:print('tamper rejected',name)
        else:raise ArithmeticError
    print('PASS rational corridor tests')
if __name__=='__main__':main()
