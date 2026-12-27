/* Exact evaluation and interpolation of a 28-by-28 polynomial determinant.
   All residues are canonical unsigned integers. p in (10^8,10^9+10^5).
   No threading. Inputs (i,j,row,col) are coefficients of t^i z^j, i,j<=2.
   No spectral or floating-point routines are used. */
#include <stdint.h>
#include <assert.h>
typedef uint32_t R;
typedef uint64_t L;
enum { n=28, d=57 };
static R minus(R a,R b,R p){return a<b?a+p-b:a-b;}
static R mul(R a,R b,R p){return ((L)a*b)%p;}
static R recip(R h,R p){
    R x=1;
    for(R j=p-2;j;j>>=1){ if(j&1)x=mul(x,h,p);h=mul(h,h,p);}
    return x;
}
static R det(R H[n][n],R p){
    R y=1;
    for(int i=0;i<n;i++){
        if(!H[i][i]){
            int k=i+1;
            while(k<n && !H[k][i])k++;
            if(k==n)return 0;
            y=p-y;
            for(int j=i;j<n;j++){R a=H[i][j];H[i][j]=H[k][j];H[k][j]=a;}
        }
        y=mul(y,H[i][i],p);
        R u=recip(H[i][i],p);
        for(int k=i+1;k<n;k++){
            R m=mul(u,H[k][i],p);
            if(m)for(int j=i+1;j<n;j++)H[k][j]=minus(H[k][j],mul(m,H[i][j],p),p);
        }
    }
    return y;
}
static void interpolate(R a[d],R inv[d],R p){
    /* a_j=f(j). Form forward divided differences and convert Newton basis. */
    for(int r=1;r<d;r++)for(int j=d-1;j>=r;j--)
        a[j]=mul(minus(a[j],a[j-1],p),inv[r],p);
    for(int i=d-2;i>=0;i--)for(int j=i;j<d-1;j++)
        a[j]=minus(a[j],mul(i,a[j+1],p),p);
}
void surface(R A[3][3][n][n],R p,R out[d][d]){
    assert(p>100000000u && p<=1000100000u);
    R inv[d]={0};for(int i=1;i<d;i++)inv[i]=recip(i,p);
    R hv[3][n][n],H[n][n],b[d];
    for(int i=0;i<9*n*n;i++)assert(((R*)A)[i]<p);
    for(R t=0;t<d;t++){
        for(int h=0;h<3;h++)for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            hv[h][i][j]=((L)A[2][h][i][j]*t*t+(L)A[1][h][i][j]*t+A[0][h][i][j])%p;
        for(R z=0;z<d;z++){
            for(int i=0;i<n;i++)for(int j=0;j<n;j++)
                H[i][j]=((L)hv[2][i][j]*z*z+(L)hv[1][i][j]*z+hv[0][i][j])%p;
            out[t][z]=det(H,p);
        }
        interpolate(out[t],inv,p);
    }
    for(int j=0;j<d;j++){
        for(int i=0;i<d;i++)b[i]=out[i][j];
        interpolate(b,inv,p);
        for(int i=0;i<d;i++)out[i][j]=b[i];
    }
}

