/* Expose a single genuine power iteration on exactly dyadic unitary gates.
   Print hexadecimal input and output coordinates, including the score. */
#define main solver_gen_main
#ifndef IMPL
#define IMPL "search_gen.c"
#endif
#include IMPL
#undef main
static cpx root_phase(rng_t *R) {
    cpx q[4]={1,I,-1,-I};return q[rng_next(R)%4];
}
static void dyadic(cpx *A,int n,rng_t *R){
    for(int i=0;i<n*n;i++)A[i]=0;
    for(int i=0;i<n;i++)A[i*n+i]=1;
    for(int l=0;l<4;l++){
        for(int a=n-1;a>0;a--){
            int b=(int)(rng_next(R)%(a+1));
            for(int j=0;j<n;j++){cpx t=A[a*n+j];A[a*n+j]=A[b*n+j];A[b*n+j]=t;}
        }
        for(int a=0;a<n;a+=2){
            cpx u=root_phase(R)*(1+I)*.5;
            cpx v=root_phase(R)*(1+I)*.5;
            for(int j=0;j<n;j++){
                cpx x=A[a*n+j],y=A[(a+1)*n+j];
                A[a*n+j]=u*(x+y);
                A[(a+1)*n+j]=v*(x-y);
            }
        }
    }
}
static void output(cpx *A,int n){
    for(int i=0;i<n;i++)printf("%a %a%c",creal(A[i]),cimag(A[i]),i+1==n?'\n':' ');
}
int main(void){
    rng_t rng;rng_seed(&rng,4947519);
    for(int a=2;a<=4;a++)for(int b=a;b<=4;b++){
        cpx H[4][MAX_N*MAX_N],X[2][MAX_H*MAX_H];
        printf("G %d %d\n",a,b);
        for(int j=0;j<4;j++){
            int n=(j<2?4*a:4*b);
            dyadic(H[j],n,&rng);
            output(H[j],n*n);
        }
        int m=4*a*b;
        for(int j=0;j<2;j++){
            for(int k=0;k<m;k++) {
                int t=(int)(rng_next(&rng)%17)-8;
                int v=(int)(rng_next(&rng)%17)-8;
                X[j][k]=t+I*v;
            }
            output(X[j],m);
        }
        double f=eval_fg_gen(a,b,H[0],H[1],H[2],H[3],X[0],X[1],NULL,NULL,NULL,NULL);
        double w=top_XpXq(a,b,H[0],H[1],H[2],H[3],X[0],X[1],1,0,1,&rng);
        printf("%a %a\n",f,w);
        for(int j=0;j<2;j++)output(X[j],m);
    }
    return 0;
}

