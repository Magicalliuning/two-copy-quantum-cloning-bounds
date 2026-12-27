/* Directed integer Schur lower bounds for Hermitian matrices.
   The input consists solely of the complex upper triangle as decimal integers.
   Linked to the system's existing GMP runtime on the isolated WSL host.
   No threads. All products, quotients and pivots have arbitrary precision. */
#include <stdint.h>
#include <stdlib.h>
#include <stddef.h>
typedef struct {int allocated,size; unsigned long *limbs;} Big;
extern void __gmpz_init(Big *);
extern void __gmpz_clear(Big *);
extern int __gmpz_set_str(Big *,const char *,int);
extern void __gmpz_mul(Big *,const Big *,const Big *);
extern void __gmpz_addmul(Big *,const Big *,const Big *);
extern void __gmpz_submul(Big *,const Big *,const Big *);
extern void __gmpz_fdiv_q(Big *,const Big *,const Big *);
extern void __gmpz_sub(Big *,const Big *,const Big *);
extern void __gmpz_sub_ui(Big *,const Big *,unsigned long);
extern int __gmpz_cmp_ui(const Big *,unsigned long);
extern size_t __gmpz_sizeinbase(const Big *,int);
typedef struct{Big r,i;} Pair;
#define E(i,j) A[(i)*n+(j)]
int prove(int n,const char **input,int *bits){
    if(n<1 || n>2000)return -10001;
    Pair *A=calloc((size_t)n*n,sizeof(Pair));
    if(!A)return -10002;
    Big tmp,q;__gmpz_init(&tmp);__gmpz_init(&q);
    int h=0,ret=0,real=1;
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){
        __gmpz_init(&E(i,j).r);__gmpz_init(&E(i,j).i);
        if(__gmpz_set_str(&E(i,j).r,input[h++],10))ret=-10003;
        if(__gmpz_set_str(&E(i,j).i,input[h++],10))ret=-10004;
        if(__gmpz_cmp_ui(&E(i,j).i,0)){
            real=0;
            if(i==j)ret=-10005;
        }
    }
    if(ret)goto end;
    for(int i=0;i<n;i++){
        Big *d=&E(i,i).r;
        if(__gmpz_cmp_ui(d,0)<=0){ret=-i-1;break;}
        bits[i]=(int)__gmpz_sizeinbase(d,2);
        for(int j=i+1;j<n;j++){
            Pair *a=&E(i,j);
            if(__gmpz_cmp_ui(&a->r,0) || (!real && __gmpz_cmp_ui(&a->i,0))){
                for(int k=j;k<n;k++){
                    Pair *b=&E(i,k),*c=&E(j,k);
                    /* conj(a)*b = (ar br + ai bi) + i(ar bi - ai br). */
                    __gmpz_mul(&tmp,&a->r,&b->r);
                    if(!real)__gmpz_addmul(&tmp,&a->i,&b->i);
                    __gmpz_fdiv_q(&q,&tmp,d);
                    __gmpz_sub(&c->r,&c->r,&q);
                    if(!real && k>j){
                        __gmpz_mul(&tmp,&a->r,&b->i);
                        __gmpz_submul(&tmp,&a->i,&b->r);
                        __gmpz_fdiv_q(&q,&tmp,d);
                        __gmpz_sub(&c->i,&c->i,&q);
                    }
                }
            }
            /* Rounding per entry has magnitude <2, including complex entries. */
            __gmpz_sub_ui(&E(j,j).r,&E(j,j).r,2*(n-i));
        }
    }
end:
    for(int i=0;i<n;i++)for(int j=i;j<n;j++){
        __gmpz_clear(&E(i,j).r);__gmpz_clear(&E(i,j).i);
    }
    __gmpz_clear(&tmp);__gmpz_clear(&q);free(A);
    return ret;
}

