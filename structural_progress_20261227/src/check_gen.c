#define main legacy_gen_main
#ifndef FNAME
#define FNAME "search_gen.c"
#endif
#include FNAME
#undef main
int main(void) {
    rng_t rng;rng_seed(&rng,271231415);
    int count=0, fail=0;
    double maxstep=0.,maxfd=0.,maxu=0.;
    for(int da=2;da<=4;da++) for(int db=da;db<=4;db++)for(int t=0;t<15;t++){
        cpx gates[4][MAX_N*MAX_N],grad[4][MAX_N*MAX_N],tmp[MAX_N*MAX_N],X[2][MAX_H*MAX_H];
        int n[4]={4*da,4*da,4*db,4*db};int h=4*da*db;
        for(int w=0;w<4;w++){
            rand_unitary(n[w],1,gates[w],&rng);
            for(int i=0;i<n[w];i++)for(int j=0;j<n[w];j++){
                cpx z=0.;
                for(int l=0;l<n[w];l++)z+=conj(gates[w][l*n[w]+i])*gates[w][l*n[w]+j];
                maxu=fmax(maxu,cabs(z-(i==j)));
            }
        }
        for(int k=0;k<2;k++)for(int i=0;i<h;i++)X[k][i]=rng_n(&rng)+I*rng_n(&rng);
#define ARGS da,db,gates[0],gates[1],gates[2],gates[3],X[0],X[1]
        double f=eval_fg_gen(ARGS,grad[0],grad[1],grad[2],grad[3]);
        for(int w=0;w<4;w++){
            cpx hdir[MAX_N*MAX_N];double eps=2e-6,pred=0;
            for(int i=0;i<n[w]*n[w];i++){hdir[i]=(rng_n(&rng)+I*rng_n(&rng))/n[w];pred+=creal(conj(hdir[i])*grad[w][i]);}
            memcpy(tmp,gates[w],n[w]*n[w]*sizeof(cpx));
            for(int i=0;i<n[w]*n[w];i++)gates[w][i]=tmp[i]+eps*hdir[i];
            double plus=eval_fg_gen(ARGS,NULL,NULL,NULL,NULL);
            for(int i=0;i<n[w]*n[w];i++)gates[w][i]=tmp[i]-eps*hdir[i];
            double minus=eval_fg_gen(ARGS,NULL,NULL,NULL,NULL);
            memcpy(gates[w],tmp,n[w]*n[w]*sizeof(cpx));
            double err=fabs(pred-(plus-minus)/(2*eps));
            if(!isfinite(err)||err>2e-8)fail++;
            maxfd=fmax(maxfd,err);
        }
        // The one-step Rayleigh value is that of the supplied input. No convergence assumption.
        double u=top_XpXq(ARGS,1,0,1,&rng);double err=fabs(f-u);
        if(!isfinite(err)||err>2e-11)fail++;
        maxstep=fmax(maxstep,err);
#ifndef NEGATIVE
        if(t==0){
            char name[128];snprintf(name,sizeof(name),"checks/random_gen_%d%d_1_0.txt",da,db);
            FILE *fp=fopen(name,"w");if(!fp)abort();
            double f2=eval_fg_gen(ARGS,NULL,NULL,NULL,NULL);
            fprintf(fp,"%d %d 1 1 1 0 %.17g\n",da,db,f2);
            for(int k=0;k<6;k++){
                cpx *q=k<4?gates[k]:X[k-4];int len=k<4?n[k]*n[k]:h;
                for(int i=0;i<len;i++)fprintf(fp,"%.17g %.17g\n",creal(q[i]),cimag(q[i]));
            }
            fclose(fp);
        }
#endif
        count++;
    }
    printf("complex one-step cases=%d direct gradient directions=%d max_step_abs=%.10g max_fd_abs=%.10g max_unit=%.10g fails=%d\n",count,4*count,maxstep,maxfd,maxu,fail);
    return fail?2:0;
}
