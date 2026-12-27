"""Check the recorded rational certificate without solver, search or data imports.
The hypotheses here are the printed moment bounds, separately checked by
exact_moment.py and the older supporting inequalities of MOMENTS.md.
"""
from fractions import Fraction as Q
from pathlib import Path
import re
if not __debug__:raise RuntimeError('assertions required')
s=Q('5.19704249929');delta=Q(1,400)
assert 5<s<6 and s**3-2*s**2-17*s+2<0
vl,vu,tl,tu=map(Q,('.88677','.95087','.17863','.65955'))
assert Q(4,5)*s-Q('3.2708635')>vl and Q('3.5493887')-s/2<vu
assert Q('7.9716366')-3*s/2<Q('.17608')
assert (s-Q('5.1648884'))/Q('.18')>tl and (Q('5.2959736')-s)/Q('.15')<tu
d=(2-s+16*vu/(s-1))/4
# The rounded vu can weaken a lower bound. Only .08741 is needed.
for y in (tl,Q('.37')):assert (s-Q('5.1880063')+y/4)/Q('.45')-y*y>Q('.08741')
for y in (Q('.37'),tu):assert y-y*y-d>Q('.08741')
def parse():
    tab=Path('checks/affine_table.inc').read_text().splitlines()
    assert len(tab)==19
    out={}
    for line in tab[2:]:
        col=[s.strip() for s in line.split('|')[1:-1]]
        key=re.fullmatch(r'\[(\w+)\]\(checks/moment_\1.json\)',col[0])[1]
        assert key not in out and len(col)==8
        B=Q(col[5])
        if key in ('gup','lowmix'):out[key]=B
        else:
            a,b,q=map(Q,col[1:4]);assert q>0
            out[key]=(b,a,a*a+(s-B)/q)
    assert out.pop('gup')==Q('5.2246565') and out.pop('lowmix')==Q('4.8200763')
    return out
cut=(s-Q('4.8200763'))*Q(5,2)
assert cut==Q(37696619929,40000000000)
g0=Q(9,20)**2+(Q('5.2246565')-s)*Q(10,3)-delta
L=Q('.08741')-delta
assert L>0 and g0+delta<Q('.29455')
def quadratic(A,B,C):
    assert A>0 and C>0
    if B<0:
        z=-B/(2*C)
        assert A+B*z+C*z*z>0
def verify(rows,params):
    # Order the binary paths as dyadic intervals on [0,1].
    frontier=Q(0);segments=empty=0
    for row in rows:
        path,x,X,y,Y,chain=row.split('\t')
        assert re.fullmatch('[01]+',path)
        p=Q(int(path,2),2**len(path))
        assert p==frontier
        frontier=p+Q(1,2**len(path))
        coords=[]
        for bits,lo,hi in [(path[::2],vl,vu),(path[1::2],tl,tu)]:
            step=(hi-lo)/2**len(bits)
            l=lo+step*int(bits,2)
            coords.extend([l,l+step])
        x,X,y,Y=map(Q,(x,X,y,Y))
        assert coords==[x,X,y,Y]
        if chain=='empty':
            assert X+Y/4<=cut
            empty+=1
            continue
        xl=max(x,cut-Y/4);yl=max(y,4*(cut-X))
        assert Q(1,2)<xl<=X<1 and yl<=Y
        U=g0-max(Q(0),yl-Q('.45'),Q('.45')-Y)**2
        assert L<U
        V=xl-xl*xl-delta
        nodes=[]
        for key in chain.split(','):
            if key=='mass':
                b=Q(0);a=X-X*X-Q('.08804')-delta
            else:
                b,c,D=params[key]
                low=xl-c-max(b*yl,b*Y)
                high=X-c-min(b*yl,b*Y)
                a=D-delta*(1+b*b)-max(low**2,high**2)
            assert a>0
            nodes.append((b,a))
        assert nodes[0][0]<0<nodes[-1][0]
        for b,a in (nodes[0],nodes[-1]):
            quadratic(a,a-V+L*b*b,L*b*b)
            segments+=1
        for (b,a),(h,c) in zip(nodes,nodes[1:]):
            assert b<h
            quadratic(a,a+c-U*(h-b)**2,c)
            segments+=1
    assert frontier==1
    return len(rows),empty,segments
def reject(rows,params):
    try:verify(rows,params)
    except (AssertionError,ValueError,KeyError):return
    raise ArithmeticError('tamper accepted')
def main():
    cells=Path('checks/chord_cells.tsv').read_text().splitlines()
    assert cells[0].split('\t')==['binary_path','v_lower','v_upper','t_lower','t_upper','tail_to_tail_proof']
    params=parse();rows=cells[1:]
    print('PASS independent rational partition reader: leaves, empty, positive quadratics',verify(rows,params))
    reject(rows[1:],params);reject(rows[:1]+rows,params)
    for replacement in ['empty','n40l,n80,p15','n80,p70','mass,p15']:
        reject([rows[0].rsplit('\t',1)[0]+'\t'+replacement]+rows[1:],params)
    p=dict(params);p['p15']=(Q(3,20),Q(857,1000),Q(0));reject(rows,p)
    print('PASS 7 tamper tests: skipped, repeated, falsely empty, unordered, gap, missing tail, damaged support')
    # Infer a determinant and inscribed area from earlier strict variance bounds.
    assert delta*(Q('.005193080')+Q('.08741142')-delta)>Q(3,200)**2
    assert 4*delta==Q(1,10)**2
    print('PASS determinant > (3/200)^2, difference disk radius 1/10, inscribed area > 3 pi/400')
if __name__=='__main__':main()
