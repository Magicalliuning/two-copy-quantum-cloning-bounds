/* Three-variable determinant interpolation. Single thread.
   Variables u,z,c. z enters the determinant only through y=z^2,
   an identity checked coefficientwise by the calling program.
   57 nodes in u, 29 nodes in y, and 29 nodes in c. */
#include <stdint.h>
#include <assert.h>
#include <string.h>
typedef uint32_t R;
typedef uint64_t L;
enum {N=28, D=57, K=29};
typedef struct { R p; L div; } Prime;
static inline R sub(R a,R b,R p) {return a<b?a+p-b:a-b;}
static inline R add(R a,R b,R p) {return a+b>=p?a+b-p:a+b;}
/* q=floor(2^64/p). For 0<=x<p^2<2^60, floor(x*q/2^64) misses
   floor(x/p) by at most one from below. Ordinary exact integer remainder. */
static inline R mul(R a,R b,Prime t) {
    L x=(L)a*b;
    L q=(L)(((__uint128_t)x*t.div)>>64);
    R r=(R)(x-q*t.p);
    return r>=t.p?r-t.p:r;
}
static R inv(R h,Prime t) {
    R x=1;
    for (R j=t.p-2;j;j>>=1) { if (j&1)x=mul(x,h,t);h=mul(h,h,t); }
    return x;
}
static R det(R A[N][N],Prime t) {
    R v=1,p=t.p;
    for(int i=0;i<N;i++) {
        if(!A[i][i]){
            int l=i+1;
            while(l<N && !A[l][i])l++;
            if(l==N)return 0;
            v=p-v;
            for(int j=i;j<N;j++){
                R x=A[i][j];A[i][j]=A[l][j];A[l][j]=x;
            }
        }
        v=mul(v,A[i][i],t);
        if(i==N-1)break;
        R w=inv(A[i][i],t);
        for(int j=i+1;j<N;j++){
            if(!A[j][i])continue;
            R b=mul(A[j][i],w,t);
            for(int k=i+1;k<N;k++)A[j][k]=sub(A[j][k],mul(b,A[i][k],t),p);
        }
    }
    return v;
}
static void coeff(R a[],int n,int square,Prime t,const R reciprocals[]) {
    for(int r=1;r<n;r++)for(int j=n-1;j>=r;j--){
        R factor=reciprocals[r];
        if(square)factor=mul(factor,reciprocals[2*j-r],t);
        a[j]=mul(sub(a[j],a[j-1],t.p),factor,t);
    }
    for(int j=n-2;j>=0;j--){
        R b=(R)(square?j*j:j);
        for(int i=j;i<n-1;i++)a[i]=sub(a[i],mul(b,a[i+1],t),t.p);
    }
}
int tensor(R A[2][3][3][N][N],R p,R out[D][K][K]) {
    if(p<=100000000 || p>=1000000000)return 1;
    Prime t={p,(L)(((__uint128_t)1<<64)/p)};
    for(int i=0;i<2*9*N*N;i++)if(((R*)A)[i]>=p)return 2;
    R reciprocal[D];reciprocal[0]=0;
    for(R i=1;i<D;i++) {
        reciprocal[i]=inv(i,t);
        if((L)i*reciprocal[i]%p!=1)return 3;
    }
    R B[2][3][N][N],C[2][N][N],H[N][N],tmp[D];
    for(R u=0;u<D;u++){
        for(int e=0;e<2;e++)for(int z=0;z<3;z++)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
            B[e][z][i][j]=((L)u*u*A[e][2][z][i][j]+(L)u*A[e][1][z][i][j]+A[e][0][z][i][j])%p;
        }
        for(R z=0;z<K;z++){
            for(int e=0;e<2;e++)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
                C[e][i][j]=((L)z*z*B[e][2][i][j]+(L)z*B[e][1][i][j]+B[e][0][i][j])%p;
            }
            for(int c=0;c<K;c++){
                memcpy(H,C[0],sizeof(H));
                out[u][z][c]=det(H,t);
                if(c+1<K)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
                    C[0][i][j]=add(C[0][i][j],C[1][i][j],p);
                }
            }
            coeff(out[u][z],K,0,t,reciprocal);
        }
        for(int c=0;c<K;c++){
            for(int j=0;j<K;j++)tmp[j]=out[u][j][c];
            coeff(tmp,K,1,t,reciprocal);
            for(int j=0;j<K;j++)out[u][j][c]=tmp[j];
        }
    }
    for(int j=0;j<K;j++)for(int c=0;c<K;c++){
        for(int i=0;i<D;i++)tmp[i]=out[i][j][c];
        coeff(tmp,D,0,t,reciprocal);
        for(int i=0;i<D;i++)out[i][j][c]=tmp[i];
    }
    return 0;
}

