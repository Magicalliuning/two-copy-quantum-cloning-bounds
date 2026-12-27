#define main legacy_main
#ifndef FNAME
#define FNAME "../originals/search_perm_sym.c"
#endif
#include FNAME
#undef main
int main(void) {
    self_test();
    rng_t state; rng_seed(&state,270228);
    int fails=0, count=0;
    double worst=0, ws=0;
    for(int m=4;m<=24;m+=2) for(int k=0;k<50;++k) {
        int n=2*m,sp[MAX_N],p[MAX_N],cp[]={0,5,1,3,4,2,6,7};
        double sg[MAX_N],su[MAX_N],A[MAX_N*MAX_N]={0},R[MAX_N*MAX_N],K[MAX_M*MAX_M],X[MAX_M*MAX_M],Z[MAX_M*MAX_M];
        build_S_perm(m,k%3,sp,sg);
        for(int i=0;i<n;i++){p[i]=i;su[i]=((k%2)&&(rng_next(&state)&1))?-1:1;}
        for(int i=1;i<n;i++){int j=rng_next(&state)%(i+1),t=p[i];p[i]=p[j];p[j]=t;}
        if(!k&&m==4) memcpy(p,cp,sizeof(cp));
        for(int i=0;i<n;i++)A[p[i]*n+i]=su[i];
        compute_RK(m,sp,sg,A,R,K);
        rng_t st=state;
        // One power step from identical random symmetric X tests the operator action,
        // not just its top eigenvalue. Then test on the vector returned by sparse PI.
        eval_perm(m,sp,sg,p,su,X,1,&state);
        top_X(m,R,K,Z,1,1,&st);
        double diff=0;for(int i=0;i<m*m;i++)diff=fmax(diff,fabs(X[i]-Z[i]));
        double val=eval_perm(m,sp,sg,p,su,X,350,&state);
        double direct=eval_only(m,sp,sg,A,X);
        double err=fabs(direct-val);
        if(diff>1e-12 || !isfinite(err))fails++;
        worst=fmax(worst,diff);ws=fmax(ws,err);count++;
        if((m==4 && k<4))printf("m=%d case=%d one_step_inf=%.4g sparse_prev=%.15g dense_on_final=%.15g\n",m,k,diff,val,direct);
    }
    printf("actions=%d fails=%d max_action_inf=%.10g max_score_mismatch=%.10g\n",count,fails,worst,ws);
    return fails?2:0;
}
