/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g23_mpi_dispatch.h"

#include <stdint.h>
#include <string.h>

OMXStatus omx_p1g23_partition(size_t n,int rank,int nranks,
    size_t *begin,size_t *end)
{
    size_t q,r,id;
    if(!begin||!end)return OMX_E_NULL;
    if(nranks<=0||rank<0||rank>=nranks)return OMX_E_RANGE;
    id=(size_t)rank;q=n/(size_t)nranks;r=n%(size_t)nranks;
    /* Products and sums are bounded by n, including SIZE_MAX. */
    *begin=id*q+(id<r?id:r);
    *end=*begin+q+(id<r);
    return OMX_OK;
}

OMXStatus omx_p1g23_mpi_init(int *argc,char ***argv,int *owned)
{
    int initialized=0,finalized=0,provided=0,main_thread=0;
    if(!owned)return OMX_E_NULL;
    *owned=0;
    if(MPI_Initialized(&initialized)!=MPI_SUCCESS ||
       MPI_Finalized(&finalized)!=MPI_SUCCESS || finalized)return OMX_E_UNSUPPORTED;
    if(!initialized){
        if(MPI_Init_thread(argc,argv,MPI_THREAD_FUNNELED,&provided)!=MPI_SUCCESS)
            return OMX_E_UNSUPPORTED;
        *owned=1;
    }else if(MPI_Query_thread(&provided)!=MPI_SUCCESS)return OMX_E_UNSUPPORTED;
    if(provided<MPI_THREAD_FUNNELED ||
       MPI_Is_thread_main(&main_thread)!=MPI_SUCCESS || !main_thread)
        return OMX_E_UNSUPPORTED;
    return OMX_OK;
}

static OMXStatus collective_status(MPI_Comm comm,OMXStatus st)
{
    int local=(int)st,global=0;
    if(local<OMX_OK||local>OMX_E_MEMORY)local=OMX_E_RANGE;
    if(MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        return OMX_E_UNSUPPORTED;
    return (OMXStatus)global;
}

OMXStatus omx_p1g23_mpi_dispatch(MPI_Comm comm,size_t n,
    const char *sha,OMXStatus local,OMXP1G23MPIWorker worker,
    OMXP1G23MPIRoot finish,void *context)
{
    int rank,nranks,main_thread=0,provided=0,inter=0;
    size_t begin,end;
    uint64_t root_n;
    char root_sha[65]={0};
    OMXStatus st;
    _Static_assert(sizeof(size_t)<=sizeof(uint64_t),"size_t exceeds MPI count representation");
    if(MPI_Query_thread(&provided)!=MPI_SUCCESS || provided<MPI_THREAD_FUNNELED ||
       MPI_Is_thread_main(&main_thread)!=MPI_SUCCESS || !main_thread)
        return OMX_E_UNSUPPORTED;
    if(MPI_Comm_test_inter(comm,&inter)!=MPI_SUCCESS || inter ||
       MPI_Comm_rank(comm,&rank)!=MPI_SUCCESS ||
       MPI_Comm_size(comm,&nranks)!=MPI_SUCCESS)return OMX_E_UNSUPPORTED;
#ifdef OMX_PRODUCTION_BUILD
    if(local==OMX_OK && (!n || !omx_session_ref_valid(sha) ||
       !worker || (rank==0&&!finish)))
#else
    if(local==OMX_OK && (!n || !sha || strlen(sha)!=64 ||
       strspn(sha,"0123456789abcdef")!=64 || !worker || (rank==0&&!finish)))
#endif
        local=OMX_E_RANGE;
    st=collective_status(comm,local);
    if(st!=OMX_OK)return st;
    root_n=(uint64_t)n;
    if(rank==0)memcpy(root_sha,sha,65);
    if(MPI_Bcast(&root_n,1,MPI_UINT64_T,0,comm)!=MPI_SUCCESS ||
       MPI_Bcast(root_sha,65,MPI_CHAR,0,comm)!=MPI_SUCCESS)
        return OMX_E_UNSUPPORTED;
    local=((uint64_t)n!=root_n || strcmp(root_sha,sha))?OMX_E_GEOMETRY:OMX_OK;
    st=collective_status(comm,local);
    if(st!=OMX_OK)return st;
    local=omx_p1g23_partition(n,rank,nranks,&begin,&end);
    if(local==OMX_OK)local=worker(begin,end,rank,context);
    st=collective_status(comm,local);
    if(st!=OMX_OK)return st;
    local=rank==0?finish(nranks,context):OMX_OK;
    return collective_status(comm,local);
}
