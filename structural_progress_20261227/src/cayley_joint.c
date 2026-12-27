/*
 * Real and complex Stiefel/coupled-state kernel for the unsigned cloning game.
 * The only distributional input is A,X, passed in by the independent Python harness.
 * Compile twice with -DCOMPLEX=0/1. Scipy's private LP64 CBLAS symbols are loaded by ctypes.
 * d = active rank parameter. n=4*private, m=n/2. Row-major. C99 complex representation.
 */
#include <complex.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#define N 111
#define T 112
#if COMPLEX
typedef double _Complex F;
#define H 113
#define CN(x) conj(x)
#define REAL(x) creal(x)
extern void scipy_cblas_zgemm(int,int,int,int,int,int,const void*,const void*,int,const void*,int,const void*,void*,int);
extern int scipy_LAPACKE_zgesv(int,int,int,F*,int,int*,F*,int);
#define solve scipy_LAPACKE_zgesv
#else
typedef double F;
#define H 112
#define CN(x) (x)
#define REAL(x) (x)
extern void scipy_cblas_dgemm(int,int,int,int,int,int,double,const double*,int,const double*,int,double,double*,int);
extern int scipy_LAPACKE_dgesv(int,int,int,F*,int,int*,F*,int);
#define solve scipy_LAPACKE_dgesv
#endif
#define MEM 8
extern int scipy_openblas_get_num_threads(void);
static inline void gem(int u,int v,int m,int n,int k,double a,const F*A,int i,const F*B,int j,double b,F*C,int l){
#if COMPLEX
    F aa=a,bb=b;
    scipy_cblas_zgemm(101,u,v,m,n,k,&aa,A,i,B,j,&bb,C,l);
#else
    scipy_cblas_dgemm(101,u,v,m,n,k,a,A,i,B,j,b,C,l);
#endif
}
static inline double realdot(int n, const F* a, const F* b){
    double r=0;
    for(int i=0;i<n;i++) r+=REAL(CN(a[i])*b[i]);
    return r;
}
static inline double mag(int n,const F*a){return sqrt(fmax(0,realdot(n,a,a)));}
static void add(int n,F*a,double k,const F*b){for(int i=0;i<n;i++) a[i]+=k*b[i];}
static void smul(int n,F*a,double k){for(int i=0;i<n;i++) a[i]*=k;}
/* F derivative in a left skew-Hermitian direction and on the Frobenius sphere.
 * m0=2(v-||K X K^T||^2). Objective = r+4*g*v + lam*m0 - rho*(m0-goal)^2. */
static double score(int n,int d,int neg,double g,double lam,double rho,double goal,const F*A,const F*X,F*gr,double*out){
    const int m=n/2,p=n/4,l=2*d,q=d*d,h=n*n;
    F SA[n*l],R[l*l],K[m*d],Z[m*d],Y[q],L[q],Q[m*m];
    F Z1[m*d],D[l*l],J[n*l],V[h];
    for(int i=0;i<n;i++){
        int t=i/p, j=((t%2)*2+t/2)*p+i%p;
        if(i%p>=neg) memcpy(SA+i*l,A+j*l,l*sizeof(F));
        else for(int a=0;a<l;a++) SA[i*l+a]=-A[j*l+a];
    }
    gem(H,N,l,l,n,1,A,l,SA,l,0,R,l);
    memset(Y,0,sizeof(Y));
    for(int i=0;i<2;i++) for(int j=0;j<2;j++){
        gem(N,N,d,d,d,1,R+(i*l+j)*d,l,X,d,0,L,d);
        gem(N,T,d,d,d,1,L,d,R+(j*l+i)*d,l,1,Y,d);
        if(gr) gem(T,H,d,d,d,1,L,d,X,d,0,D+(i*l+j)*d,l);
    }
    for(int i=0;i<m;i++) for(int j=0;j<d;j++) K[i*d+j]=.5*(A[i*l+j]+A[(i+m)*l+d+j]);
    gem(N,N,m,d,d,1,K,d,X,d,0,Z,d);
    gem(N,T,m,m,d,1,Z,d,K,d,0,Q,m);
    const double r=realdot(q,X,Y),v=realdot(m*d,Z,Z),a=realdot(m*m,Q,Q),m0=2*(v-a);
    const double f=r+4*g*v,pen=lam*m0-rho*(m0-goal)*(m0-goal);
    const double eta=lam-2*rho*(m0-goal);
    out[0]=f;out[1]=r;out[2]=v;out[3]=m0;out[4]=f+pen;
    if(!gr)return f+pen;
    F *GX=gr+h;
    if(eta!=0){
        for(int i=0;i<m*d;i++)Z1[i]=CN(K[i]);
        /* Q=K X K^T is linear in X but quadratic in K. */
        gem(N,N,m,d,m,-2*eta,Q,m,Z1,d,0,J,d);
        smul(m*d,Z,4*g+2*eta);
        add(m*d,Z,1,J);
    }else smul(m*d,Z,4*g);
    gem(H,N,d,d,m,1,K,d,Z,d,1,Y,d);
    if(eta!=0)add(m*d,Z,1,J);
    for(int i=0;i<d;i++)for(int j=0;j<d;j++)GX[i*d+j]=Y[i*d+j]+Y[j*d+i]-2*(f+eta*m0)*X[i*d+j];
    gem(N,N,n,l,l,4,SA,l,D,l,0,J,l);
    gem(N,H,m,d,d,1,Z,d,X,d,0,Z1,d);
    for(int i=0;i<m;i++)for(int j=0;j<d;j++){
        J[i*l+j]+=Z1[i*d+j];J[(i+m)*l+d+j]+=Z1[i*d+j];
    }
    gem(N,H,n,n,l,1,J,l,A,l,0,V,n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)gr[i*n+j]=.5*(V[i*n+j]-CN(V[j*n+i]));
    return f+pen;
}
static int retract(int n,int d,const F*A,const F*X,const F*P,double alpha,F*B,F*Y){
    int l=2*d,h=n*n,q=d*d;
    F W[h];int ip[n];
    /* B = 2*(I - alpha W/2)^{-1} A - A, a norm-preserving left Cayley update */
    for(int a=0;a<h;a++) W[a]=(-.5*alpha)*P[a];
    for(int i=0;i<n;i++)W[i*n+i]+=1;
    memcpy(B,A,n*l*sizeof(F));
    if(solve(101,n,l,W,n,ip,B,l))return 1;
    for(int i=0;i<n*l;i++)B[i]=2*B[i]-A[i];
    for(int i=0;i<q;i++)Y[i]=X[i]+alpha*P[h+i];
    double r=mag(q,Y);
    if(!(r>1e-12))return 2;
    smul(q,Y,1/r);
    return 0;
}
/* out[5:9] = residual, completed steps, accepted plain f maximum, hit flag.
 * Stop immediately on any f>s+1e-10. Return the actual trial for independent inspection. */
int run(int n,int d,int neg,int steps,double g,double lam,double rho,double goal,double tol,double hit,F*A,F*X,F*gr,double*out){
    if(n%4 || n<4 || n>48 || d<1 || d>n/2 || neg<0 || neg>n/4 || steps<0)return -1;
    if(scipy_openblas_get_num_threads()!=1)return -2;
    int h=n*n,q=d*d,t=h+q,l=2*d,nn=n*l;
    F P[t],B[nn],Y[q],gg[t],ss[MEM][t],yy[MEM][t];
    double rec[MEM],co[MEM],f0=score(n,d,neg,g,lam,rho,goal,A,X,gr,out),fv[5];
    double best=out[0],scale=.14;int sz=0,head=0,done=0;
    for(int k=0;k<steps&&best<=hit;k++){
        double res=mag(t,gr);if(res<tol)break;
        memcpy(P,gr,sizeof(P));
        for(int u=1;u<=sz;u++){
            int j=(head+MEM-u)%MEM;
            co[j]=rec[j]*realdot(t,ss[j],P);add(t,P,-co[j],yy[j]);
        }
        smul(t,P,scale);
        for(int u=sz;u>=1;u--){
            int j=(head+MEM-u)%MEM;
            double v=rec[j]*realdot(t,yy[j],P);add(t,P,co[j]-v,ss[j]);
        }
        add(q,P+h,-realdot(q,P+h,X),X);
        double slope=realdot(t,gr,P);
        if(slope<=0){
            memcpy(P,gr,sizeof(P));smul(t,P,.1);slope=.1*res*res;sz=0;scale=.1;
        }
        int accepted=0;double a=1,g1;
        for(int ls=0;ls<18;ls++){
            if(retract(n,d,A,X,P,a,B,Y))return -3;
            g1=score(n,d,neg,g,lam,rho,goal,B,Y,gg,fv);
            if(!isfinite(g1))return -4;
            if(fv[0]>hit || g1>=f0+1e-4*a*slope-8e-15){accepted=1;break;}
            a*=.5;
        }
        if(!accepted)break;
        double sy=0,yy2=0;
        for(int i=0;i<t;i++){
            F v=gr[i]-gg[i];sy+=a*REAL(CN(P[i])*v);yy2+=REAL(CN(v)*v);
        }
        if(sy>1e-19 && sy>1e-7*a*mag(t,P)*sqrt(yy2)){
            for(int i=0;i<t;i++){ss[head][i]=a*P[i];yy[head][i]=gr[i]-gg[i];}
            rec[head]=1/sy;scale=fmin(.8,fmax(.006,sy/yy2));head=(head+1)%MEM;if(sz<MEM)sz++;
        }
        memcpy(A,B,sizeof(B));memcpy(X,Y,sizeof(Y));memcpy(gr,gg,sizeof(gg));
        memcpy(out,fv,sizeof(fv));best=fmax(best,fv[0]);done++;f0=g1;
    }
    out[5]=mag(t,gr);out[6]=done;out[7]=best;out[8]=best>hit;
    return isfinite(f0)?0:-5;
}
