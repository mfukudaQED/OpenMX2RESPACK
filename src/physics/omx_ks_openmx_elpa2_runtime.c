/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_ks_openmx_elpa2_optin.h"
#include <mpi.h>
#include <omp.h>
#include <mkl.h>
_Static_assert(sizeof(MPI_Fint)==sizeof(int),"MPI Fortran integer ABI");
extern int Csys2blacs_handle(MPI_Comm);
extern void Cfree_blacs_system_handle(int);
extern void Cblacs_gridinit(int *,const char *,int,int);
extern void Cblacs_gridinfo(int,int *,int *,int *,int *);
extern void Cblacs_gridexit(int);
extern void omx_elpa2_full_f(int,int,int,int,int,const OMXInputComplex *,const OMXInputComplex *,
                            OMXInputComplex *,double *,double *,int *);
OMXStatus omx_elpa2_runtime_full(int n,int nb,int threads,const OMXInputComplex *h,
    const OMXInputComplex *s,OMXInputComplex *c,double *e,double *se,int *team){
    int initialized=0,finalized=0,main_thread=0,level=0,observed=0,sys,ctx,nr,nc,pr,pc,info=1;
    MPI_Comm self=MPI_COMM_NULL;
    if(MPI_Initialized(&initialized)!=MPI_SUCCESS||!initialized||
       MPI_Finalized(&finalized)!=MPI_SUCCESS||finalized||
       MPI_Is_thread_main(&main_thread)!=MPI_SUCCESS||!main_thread||
       MPI_Query_thread(&level)!=MPI_SUCCESS||level<MPI_THREAD_FUNNELED||
       omp_in_parallel()||omp_get_max_threads()!=threads||omp_get_dynamic()||
       mkl_get_max_threads()!=1)return OMX_E_UNSUPPORTED;
#pragma omp parallel
    {
#pragma omp single
        observed=omp_get_num_threads();
    }
    if(observed!=threads)return OMX_E_UNSUPPORTED;
    if(MPI_Comm_dup(MPI_COMM_SELF,&self)!=MPI_SUCCESS)return OMX_E_UNSUPPORTED;
    sys=Csys2blacs_handle(self);ctx=sys;
    Cblacs_gridinit(&ctx,"Row",1,1);
    Cblacs_gridinfo(ctx,&nr,&nc,&pr,&pc);
#ifdef OMX_PRODUCTION_BUILD
    const int hermitian=1;
#else
    const int hermitian=0;
#endif
    if(nr==1&&nc==1&&pr==0&&pc==0)
        omx_elpa2_full_f(n,nb,(int)MPI_Comm_c2f(self),ctx,hermitian,h,s,c,e,se,&info);
    Cblacs_gridexit(ctx);
    Cfree_blacs_system_handle(sys);
    if(MPI_Comm_free(&self)!=MPI_SUCCESS)return OMX_E_UNSUPPORTED;
    if(info)return OMX_E_GEOMETRY;
    *team=observed;return OMX_OK;
}
