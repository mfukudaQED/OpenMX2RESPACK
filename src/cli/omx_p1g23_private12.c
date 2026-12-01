/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_private12.h"
#include "omx_respack_native_gate.h"

#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

enum { WFN, KG, NKM, WAN, UMAT, NSNB, SYMMETRY,
       LATTICE, SAMPLE, EIGEN, BANDCALC, CENTER, N_FILES };
static const char *const names[N_FILES] = {
    "dir-wfn/dat.wfn", "dir-wfn/dat.kg", "dir-wfn/dat.nkm",
    "dir-wan/dat.wan", "dir-wan/dat.umat", "dir-wan/dat.ns-nb",
    "dir-wfn/dat.symmetry", "dir-wfn/dat.lattice",
    "dir-wfn/dat.sample-k", "dir-wfn/dat.eigenvalue",
    "dir-wfn/dat.bandcalc", "dir-wan/dat.wan-center"
};

static void close_streams(OMXP1G23Private12 *o, OMXStatus *st)
{
    size_t i;
    for (i=0;i<N_FILES;++i) {
        if (o->streams[i] && fclose(o->streams[i])!=0 && st)
            *st=OMX_E_RANGE;
        o->streams[i]=NULL;
    }
}

void omx_p1g23_private12_discard(OMXP1G23Private12 *o)
{
    size_t i;
    int fd;
    struct stat sb;
    if (!o) return;
    close_streams(o,NULL);
    if (o->root) {
        fd=open(o->root,O_RDONLY|O_DIRECTORY|O_NOFOLLOW);
        if (fd>=0 && fstat(fd,&sb)==0 && sb.st_dev==o->root_dev &&
            sb.st_ino==o->root_ino) {
            for (i=0;i<N_FILES;++i) (void)unlinkat(fd,names[i],0);
            (void)unlinkat(fd,"dir-wfn",AT_REMOVEDIR);
            (void)unlinkat(fd,"dir-wan",AT_REMOVEDIR);
            (void)close(fd);
            if (lstat(o->root,&sb)==0 && sb.st_dev==o->root_dev &&
                sb.st_ino==o->root_ino) (void)rmdir(o->root);
        } else if(fd>=0) (void)close(fd);
        free(o->root);
    }
    memset(o,0,sizeof(*o));
}

OMXStatus omx_p1g23_private12_open(const char *destination,
                                  OMXP1G23Private12 *o)
{
    static const char suffix[]=".private.XXXXXX";
    struct stat sb;
    size_t i,n;
    int rootfd=-1;
    OMXStatus st=OMX_E_RANGE;
    if (!destination || !o) return OMX_E_NULL;
    if (o->root || o->finished) return OMX_E_RANGE;
    for (i=0;i<N_FILES;++i) if (o->streams[i]) return OMX_E_RANGE;
    n=strlen(destination);
    if (!n || destination[n-1]=='/' || n>SIZE_MAX-sizeof(suffix))
        return OMX_E_RANGE;
    if (lstat(destination,&sb)==0) return OMX_E_DUPLICATE;
    if (errno!=ENOENT) return OMX_E_RANGE;
    o->root=malloc(n+sizeof(suffix));
    if (!o->root) return OMX_E_MEMORY;
    memcpy(o->root,destination,n);
    memcpy(o->root+n,suffix,sizeof(suffix));
    if(o->direct_destination)o->root[n]='\0';
    if (o->direct_destination ? mkdir(o->root,0700)!=0 : !mkdtemp(o->root)) {
        free(o->root);
        o->root=NULL;
        return errno==EEXIST?OMX_E_DUPLICATE:OMX_E_RANGE;
    }
    rootfd=open(o->root,O_RDONLY|O_DIRECTORY|O_NOFOLLOW);
    if(rootfd<0 || fstat(rootfd,&sb)!=0 || sb.st_uid!=geteuid())goto fail;
    o->root_dev=sb.st_dev;o->root_ino=sb.st_ino;
    if (mkdirat(rootfd,"dir-wfn",0700)!=0 ||
        mkdirat(rootfd,"dir-wan",0700)!=0) goto fail;
    for (i=0;i<N_FILES;++i) {
        int fd=openat(rootfd,names[i],
            O_RDWR|O_CREAT|O_EXCL|O_NOFOLLOW,0600);
        if (fd<0) goto fail;
        o->streams[i]=fdopen(fd,"w+b");
        if (!o->streams[i]) { (void)close(fd); goto fail; }
    }
    (void)close(rootfd);
    return OMX_OK;
fail:
    if (rootfd>=0) (void)close(rootfd);
    omx_p1g23_private12_discard(o);
    return st;
}

OMXStatus omx_p1g23_private12_bind(OMXP1G23Private12 *o,
                                  OMXP1G23FreshNative12Run *r,
                                  OMXP1G23NativeMetadata *m)
{
    size_t i;
    if (!o || !r || !m) return OMX_E_NULL;
    if (!o->root || o->finished || (r->metadata && r->metadata!=m) ||
        r->private_wfn || r->private_kg || r->private_nkm ||
        r->private_wan || r->private_umat || r->private_nsnb ||
        r->private_symmetry || m->lattice || m->sample_k ||
        m->eigenvalue || m->bandcalc || m->wan_center) return OMX_E_RANGE;
    for (i=0;i<N_FILES;++i) if (!o->streams[i]) return OMX_E_RANGE;
    r->private_wfn=o->streams[WFN]; r->private_kg=o->streams[KG];
    r->private_nkm=o->streams[NKM]; r->private_wan=o->streams[WAN];
    r->private_umat=o->streams[UMAT]; r->private_nsnb=o->streams[NSNB];
    r->private_symmetry=o->streams[SYMMETRY];
    m->lattice=o->streams[LATTICE]; m->sample_k=o->streams[SAMPLE];
    m->eigenvalue=o->streams[EIGEN]; m->bandcalc=o->streams[BANDCALC];
    m->wan_center=o->streams[CENTER]; r->metadata=m;
    return OMX_OK;
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_readback.inc"
#endif
OMXStatus omx_p1g23_private12_close_written(OMXP1G23Private12 *o)
{
    OMXStatus st=OMX_OK;
    struct stat sb;
    size_t i;
    if(!o || !o->root || o->finished)return OMX_E_RANGE;
    for(i=0;i<N_FILES;++i) {
        if(!o->streams[i] || ferror(o->streams[i]) ||
           fflush(o->streams[i])!=0 ||
           fstat(fileno(o->streams[i]),&sb)!=0 ||
           !S_ISREG(sb.st_mode) || sb.st_size<=0) {
            st=OMX_E_RANGE;
            break;
        }
    }
    close_streams(o,&st);
    if(st!=OMX_OK) {
        omx_p1g23_private12_discard(o);
        return st;
    }
    o->finished=1;
    return OMX_OK;
}

/* The production destination was created exclusively; COMPLETE is the
 * structural handoff marker, not a numerical acceptance result. */
OMXStatus omx_p1g23_private12_complete_written(OMXP1G23Private12 *o)
{
    struct stat sb;
    int dir,fd,rc;
    if(!o || !o->root || !o->finished || !o->direct_destination)
        return OMX_E_RANGE;
    dir=open(o->root,O_RDONLY|O_DIRECTORY|O_NOFOLLOW);
    if(dir<0)return OMX_E_RANGE;
    if(fstat(dir,&sb)!=0 || sb.st_dev!=o->root_dev || sb.st_ino!=o->root_ino) {
        close(dir);
        return OMX_E_RANGE;
    }
    fd=openat(dir,"COMPLETE",O_WRONLY|O_CREAT|O_EXCL|O_NOFOLLOW,0600);
    if(fd<0) {
        OMXStatus st=errno==EEXIST?OMX_E_DUPLICATE:OMX_E_RANGE;
        close(dir);
        return st;
    }
    rc=close(fd);
    if(rc!=0)(void)unlinkat(dir,"COMPLETE",0);
    close(dir);
    if(rc!=0)return OMX_E_RANGE;
    free(o->root);
    memset(o,0,sizeof(*o));
    return OMX_OK;
}
