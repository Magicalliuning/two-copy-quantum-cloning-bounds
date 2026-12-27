from pathlib import Path
def swap(s,a,b):
    assert s.count(a)==1,(a,s.count(a))
    return s.replace(a,b)
p=Path('originals/search_perm_sym.c').read_text()
p=swap(p,'''                for (int c = 0; c < m; c++) {
                    if (map_bi[bj][c] != bi_a) continue;
                    Y[a * m + c] += sa * map_sg[bj][c] * X[ca * m + map_c[bj][c]];
                }''','''                // R_{bj,bi} X R_{bj,bi} with NO transpose on the right.
                // Right row b of this block has nonzero in column c(b).
                for (int b = 0; b < m; b++) {
                    if (map_bi[bj][b] != bi_a) continue;
                    int c = map_c[bj][b];
                    Y[a*m+c] += sa * map_sg[bj][b] * X[ca*m+b];
                }''')
p=swap(p,'// Check sparsity of E (for unsigned perm E is diagonal in {0, 0.25, 0.5, 1}!)','// E can have off-diagonals, including in unsigned cases.')
p=swap(p,'''    // Check sparsity''' if False else '''    // E can have off-diagonals''','''    double initial2=0;
    for(int i=0;i<m*m;i++) initial2+=X[i]*X[i];
    for(int i=0;i<m*m;i++) X[i]/=sqrt(initial2);
    // E can have off-diagonals''')
p=swap(p,'    return val;\n}\n\ntypedef struct {','''    // report the Rayleigh quotient of the returned vector (not the penultimate)
    if (iters>=200) {
        double A[MAX_N*MAX_N]={0};
        for(int i=0;i<n;i++) A[p[i]*n+i]=psgn[i];
        return eval_only(m,s_perm,s_sgn,A,X);
    }
    return val;
}

typedef struct {''')
p=swap(p,'            record_best_cont(w, cur, A, X);','''            cur=eval_only(m,s_perm,s_sgn,A,X);
            record_best_cont(w, cur, A, X);''')
p=swap(p,'    if (mode == 1 && best > 5.19) {','''    const char *prefix=getenv("RESULT_PREFIX");
    if (prefix) {
        char dest[500]; snprintf(dest,sizeof(dest),"%s_%s_%d_%d_%llu.txt",prefix,mname,m,n_neg,(unsigned long long)seed0);
        FILE *f=fopen(dest,"w"); if(!f)abort();
        fprintf(f,"%d %d %d %d %d %d %llu %.17g\\n",mode,m,n_neg,signed_perm,nthreads*trials_per_t,iters,(unsigned long long)seed0,best);
        if(!mode) {
            for(int i=0;i<4*m*m;i++)fprintf(f,"%.17g%c",wk[bt].best_A[i],i%(2*m)==2*m-1?'\\n':' ');
            for(int i=0;i<m*m;i++)fprintf(f,"%.17g%c",wk[bt].best_X[i],i%m==m-1?'\\n':' ');
        } else {
            for(int i=0;i<2*m;i++)fprintf(f,"%d%c",wk[bt].best_p[i],i==2*m-1?'\\n':' ');
            for(int i=0;i<2*m;i++)fprintf(f,"%.0f%c",wk[bt].best_psgn[i],i==2*m-1?'\\n':' ');
        }
        fclose(f);
    }
    if (mode == 1 && best > 5.19) {''')
p=swap(p,'    int nthreads = 20;', '''    if(argc==2 && !strcmp(argv[1],"test"))return 0;
    if(argc==9) {
        int nt=atoi(argv[1]),m=atoi(argv[3]); if(nt<1||nt>3||m<4||m>24||m%2)return 2;
        run_batch(atoi(argv[2]),m,atoi(argv[4]),atoi(argv[5]),nt,atoi(argv[6]),atoi(argv[7]),strtoull(argv[8],NULL,10));return 0;
    }
    int nthreads = 1;''').replace('if (nthreads > 32) nthreads = 32;', 'if (nthreads > 3) nthreads = 3;')
p=p.replace(' W=',' proxy=').replace('Implied W','Affine proxy').replace(' + 1e-7)', ' + 1e-10)')
Path('src/search_perm_sym.c').write_text(p)
g=Path('originals/search_gen.c').read_text()
g=g.replace('Any score strictly above s certifies a strategy strictly beating tau/16!', 'A mixed excess is only a candidate. The endpoint loss still needs to be checked.')
g=g.replace('V_{q,i})^*','V_{q,i})^T').replace('V_{p,j})^*','V_{p,j})^T').replace('(Vp_j^dag Vq_i)^*','(Vp_j^dag Vq_i)').replace('Its conjugate is sum_r Vp[r, j*hB+b] conj(Vq[r, i*hB+b\'])','Do not conjugate this contraction again.')
g=swap(g,'    double best_val;','''    double best_val;
    cpx Ubest[4][MAX_N*MAX_N],Xbest[2][MAX_H*MAX_H];''')
g=swap(g,'        if (cur > w->best_val) w->best_val = cur;', '''        cur=eval_fg_gen(dA,dB,Up,Uq,Vp,Vq,Xp,Xq,NULL,NULL,NULL,NULL);
        if(!isfinite(cur))abort();
        if(cur>w->best_val) {
            w->best_val=cur;
            memcpy(w->Ubest[0],Up,nA*nA*sizeof(cpx)); memcpy(w->Ubest[1],Uq,nA*nA*sizeof(cpx));
            memcpy(w->Ubest[2],Vp,nB*nB*sizeof(cpx)); memcpy(w->Ubest[3],Vq,nB*nB*sizeof(cpx));
            memcpy(w->Xbest[0],Xp,hA*hB*sizeof(cpx)); memcpy(w->Xbest[1],Xq,hA*hB*sizeof(cpx));
        }''')
g=swap(g,'    clock_gettime(CLOCK_MONOTONIC, &t1);','''    const char *prefix=getenv("RESULT_PREFIX");
    if(prefix) {
       int bt=0;while(bt<nt && wk[bt].best_val!=best)bt++; if(bt==nt)abort();
       char dest[500];snprintf(dest,sizeof(dest),"%s_gen_%d%d_%d_%llu.txt",prefix,dA,dB,ic,(unsigned long long)seed0);
       FILE *f=fopen(dest,"w"); if(!f)abort();
       fprintf(f,"%d %d %d %d %d %llu %.17g\\n",dA,dB,ic,nt*trials_per_t,iters,(unsigned long long)seed0,best);
       for(int t=0;t<6;t++) {
         int count=t<2?16*dA*dA:t<4?16*dB*dB:4*dA*dB;
         const cpx *u=t<4?wk[bt].Ubest[t]:wk[bt].Xbest[t-4];
         for(int i=0;i<count;i++)fprintf(f,"%.17g %.17g\\n",creal(u[i]),cimag(u[i]));
       }
       fclose(f);
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);''')
g=swap(g,'    int nt = (argc > 1) ? atoi(argv[1]) : 16;', '''    if(argc==2 && !strcmp(argv[1],"test"))return 0;
    if(argc==8){
       int nt=atoi(argv[1]),dA=atoi(argv[2]),dB=atoi(argv[3]);
       if(nt<1||nt>3||dA<2||dB<2||dA>MAX_D||dB>MAX_D)return 2;
       run_gbatch(dA,dB,atoi(argv[4]),nt,atoi(argv[5]),atoi(argv[6]),strtoull(argv[7],NULL,10));return 0;
    }
    int nt = (argc > 1) ? atoi(argv[1]) : 1;''').replace('if (nt > 32) nt = 32;', 'if (nt > 3) nt = 3;')
g=g.replace(' W=',' proxy=').replace(' + 1e-7)', ' + 1e-10)')
Path('src/search_gen.c').write_text(g)
