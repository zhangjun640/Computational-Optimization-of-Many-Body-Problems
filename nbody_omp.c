#define _POSIX_C_SOURCE 200112L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <immintrin.h>
#include "timer.h"

#define ALIGN   64
#define DIM     2
#define X 0
#define Y 1
#define COMPUTE_ENERGY
#define NO_OUTPUT

static const double G = 6.673e-11;      /* m^3 / kg s^2 */

typedef struct {
    int     n;          /* 粒子数                        */
    double *restrict m; /* Mass                          */
    double *restrict sx, *restrict sy;   /* Position (SoA)   */
    double *restrict vx, *restrict vy;   /* Velocity (SoA)   */
} part_sys_t;

// 内存管理 
static inline void* aligned_malloc(size_t nbytes) {
    void *p; posix_memalign(&p, ALIGN, nbytes); return memset(p, 0, nbytes);
}
static inline void alloc_particles(part_sys_t *ps, int n) {
    ps->n = n; size_t sz = (size_t)n * sizeof(double);
    ps->m  = aligned_malloc(sz);
    ps->sx = aligned_malloc(sz);  ps->sy = aligned_malloc(sz);
    ps->vx = aligned_malloc(sz);  ps->vy = aligned_malloc(sz);
}
static inline void free_particles(part_sys_t *ps) {
    free(ps->m); free(ps->sx); free(ps->sy); free(ps->vx); free(ps->vy);
}

//命令行解析
static void Usage(char *p) {
    fprintf(stderr,"usage: %s <N> <nSteps> <dt> <outFreq> <g|i>\n",p); exit(0);
}
static void Get_args(int argc,char*argv[],int*n,int*steps,double*dt,
                     int*freq,char*gi){
    if(argc!=6)Usage(argv[0]);
    *n=strtol(argv[1],NULL,10);
    *steps=strtol(argv[2],NULL,10);
    *dt=strtod(argv[3],NULL);
    *freq=strtol(argv[4],NULL,10);
    *gi=argv[5][0];
    if(*n<=0||*steps<0||*dt<=0||(*gi!='g'&&*gi!='i'))Usage(argv[0]);
}

// 初始条件
static void Gen_init_cond(part_sys_t *ps){
    const double mass=5.0e24, gap=1.0e5, speed=3.0e4;
    #pragma omp parallel for schedule(static)
    for(int i=0;i<ps->n;i++){
        ps->m [i]=mass;
        ps->sx[i]=i*gap;  ps->sy[i]=0.0;
        ps->vx[i]=0.0;
        ps->vy[i]=(i&1)?-speed:speed;
    }
}

// 状态输出
static void Output_state(double t,const part_sys_t*ps){
#ifndef NO_OUTPUT
    printf("%.2f\n",t);
    for(int i=0;i<ps->n;i++){
        printf("%3d %10.3e  %10.3e  %10.3e  %10.3e\n",
               i,ps->sx[i],ps->sy[i],ps->vx[i],ps->vy[i]);
    }
    puts("");
#endif
}

static void Compute_forces(const part_sys_t* ps,
                           double* fx, double* fy){
    const int n = ps->n;

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < n; i++) {
        const double *sx = ps->sx;
        const double *sy = ps->sy;
        const double *m  = ps->m;

        double sx_i = sx[i], sy_i = sy[i], mi = m[i];
        double gmi  = -G * mi;
        double fx_i = 0.0, fy_i = 0.0;

        #pragma omp simd aligned(sx, sy, m : ALIGN) \
                         reduction(+: fx_i, fy_i)
        for (int k = 0; k < n; k++) {
            if (k == i) continue;
            double dx  = sx_i - sx[k];
            double dy  = sy_i - sy[k];
            double r   = sqrt(dx*dx + dy*dy);
            double inv = 1.0 / (r*r*r);          /* 1/|r|³ */
            double fac = gmi * m[k] * inv;       /* -G*mi*mk/|r|³ */
            fx_i += dx * fac;
            fy_i += dy * fac;
        }
        fx[i] = fx_i;
        fy[i] = fy_i;
    }
}


//时间推进
static void Update(part_sys_t*ps,const double*fx,const double*fy,double dt){
    #pragma omp parallel for schedule(static)
    for(int i=0;i<ps->n;i++){
        ps->sx[i]+=dt*ps->vx[i];
        ps->sy[i]+=dt*ps->vy[i];
        double fact=dt/ps->m[i];
        ps->vx[i]+=fact*fx[i];
        ps->vy[i]+=fact*fy[i];
    }
}

//能量计算
static void Compute_energy(const part_sys_t*ps,double*KE,double*PE){
    const int n=ps->n; double ke=0.0,pe=0.0;

    #pragma omp parallel for reduction(+:ke)
    for(int i=0;i<n;i++){
        double v2=ps->vx[i]*ps->vx[i]+ps->vy[i]*ps->vy[i];
        ke+=ps->m[i]*v2;
    }
    ke*=0.5;

    #pragma omp parallel for reduction(+:pe) schedule(static)
    for(int i=0;i<n-1;i++){
        for(int j=i+1;j<n;j++){
            double dx=ps->sx[i]-ps->sx[j];
            double dy=ps->sy[i]-ps->sy[j];
            double r =sqrt(dx*dx+dy*dy);
            pe+=-G*ps->m[i]*ps->m[j]/r;
        }
    }
    *KE=ke; *PE=pe;
}


int main(int argc,char*argv[]){
    int n, nSteps, outFreq; double dt; char gi;
    Get_args(argc,argv,&n,&nSteps,&dt,&outFreq,&gi);

    part_sys_t ps; alloc_particles(&ps,n);
    Gen_init_cond(&ps);  

    double *fx=aligned_malloc((size_t)n*sizeof(double));
    double *fy=aligned_malloc((size_t)n*sizeof(double));

    double KE,PE,t=0.0,start,finish;
    GET_TIME(start);
#ifdef COMPUTE_ENERGY
    Compute_energy(&ps,&KE,&PE);
    printf("   PE = %e, KE = %e, Total Energy = %e\n",PE,KE,PE+KE);
#endif
    Output_state(0.0,&ps);
    for(int step=1;step<=nSteps;step++){
        t=step*dt;
        Compute_forces(&ps,fx,fy);
        Update(&ps,fx,fy,dt);

        if(step%1==0){
#ifdef COMPUTE_ENERGY
            Compute_energy(&ps,&KE,&PE);
            printf(" istep = %d, PE = %e, KE = %e, Total = %e\n",
                   step,PE,KE,PE+KE);
#endif
            Output_state(t,&ps);
        }
    }
    GET_TIME(finish);
    printf("Elapsed time = %e seconds\n",finish-start);

    free(fx); free(fy); free_particles(&ps); return 0;
}
