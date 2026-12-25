// Exact polynomial positivity on a closed triangle, with midpoint subdivision.
// X,Y,Z are barycentric variables, left unnormalized.
import {strict as assert} from 'node:assert'
type P=Map<number,bigint>
const poly = (...w:[number,bigint][]):P=>new Map(w.filter(([,v])=>v!==0n))
const plus=(...p:P[])=>{const r:P=new Map();for(const q of p)for(const [k,v] of q)r.set(k,(r.get(k)??0n)+v);return r}
const mul=(...p:P[])=>p.reduce((a,b)=>{
 const r:P=new Map()
 for(const [k,v] of a)for(const [j,w] of b)r.set(k+j,(r.get(k+j)??0n)+v*w)
 return r
})
function n(s:number,x:P){return mul(poly([0,BigInt(s)]),x)}
const sq=(x:P)=>mul(x,x),cb=(x:P)=>mul(sq(x),x)
const one=poly([0,1n]),q=poly([1,1n])
const V=sq(sq(plus(one,q))),D=plus(one,n(8,q),n(8,sq(q)))
// g=1/V, s=1/D. (1-g)(1-g+2k) <=5(k-(1-g+k)s), k=5/8
const J=plus(V,n(-1,one))
const check1=plus(n(5,mul(V,plus(n(5,mul(D,V)),n(-8,J),n(-5,V)))),n(-1,mul(D,J,plus(n(8,J),n(10,V)))))
assert.ok([...check1.values()].every(x=>x>=0n))
console.log("Schur determinant polynomial",Array.from(check1.values()).map(String))
const check2=plus(n(29,V),n(-20,D)) // g/s <=29/20
// q in [0,3/10] or [3/10,infty). Use shift r=q-3/10:
// 10000*(29V-20D) = 4269-11480r+1340600r^2+1508000r^3+290000r^4
const r10=plus(n(10,q),n(-3,one))
const repl=plus(n(4269,one),n(-1148,r10),n(13406,sq(r10)),n(1508,cb(r10)),n(29,sq(sq(r10))))
assert.ok([...plus(n(10000,check2),n(-1,repl)).values()].every(x=>x===0n))
assert.ok(4n*4269n*(13406n-1508n*3n)>1148n**2n)
console.log("29V-20D positive by exact shift and quadratic discriminant")
type Pt=[number,number]
type Cell=[Pt,Pt,Pt]
const mid=(p:Pt,q:Pt):Pt=>[p[0]+q[0],p[1]+q[1]]
const lin=(p:number,q:number,r:number)=>poly([1,BigInt(p)],[10,BigInt(q)],[100,BigInt(r)])
function target([u,v,w]:Cell,d:number,c:number):P{
 const x=lin(u[0],v[0],w[0]),y=lin(u[1],v[1],w[1]),z=lin(d,d,d)
 const a=sq(x),b=sq(y),k=sq(z)
 const smooth=(t:P)=>mul(sq(t),plus(n(3,k),n(-2,t)))
 const pa=smooth(a),pb=smooth(b)
 return plus(n(1600,mul(plus(mul(plus(a,b),k),n(-2,mul(a,b))),cb(z))),
   n(-2255,mul(pa,plus(n(2,z),n(-1,x),n(-1,y)))),
   n(-730,mul(plus(pb,n(-1,pa)),z)),
   n(-c,mul(plus(mul(plus(a,b),sq(k)),n(-1,pa),n(-1,pb)),z)))
}
let cnt=0,fail=0
function cert(cell:Cell,d:number,c:number){
 const p=target(cell,d,c)
 for(const t of p.keys())assert.equal(t%10+Math.floor(t/10)%10+Math.floor(t/100),7)
 if([...p.values()].every(v=>v>=0n)){cnt++;console.log(c,d,JSON.stringify(cell));return}
 if(d>=4){
  fail++
  if(fail<=2) console.log("unresolved",cell,d,c,[...p.values()].filter(v=>v<0n).map(String).slice(0,5))
  return
 }
 const [a,b,e]=cell
 const u=mid(a,b),v=mid(b,e),w=mid(e,a)
 for(const g of [[mid(a,a),u,w],[mid(b,b),v,u],[mid(e,e),w,v],[u,v,w]] as Cell[])cert(g,2*d,c)
}
for(const c of [0,191])cert([[0,0],[0,1],[1,1]],1,c)
console.log({cnt,fail})
assert.equal(fail,0)
