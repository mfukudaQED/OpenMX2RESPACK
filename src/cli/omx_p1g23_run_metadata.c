/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_run_metadata.h"
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Do not accept a total from another MD step, an expression, or a duplicate. */
OMXStatus omx_p1g23_read_total_energy(const char *path,double *out)
{
    FILE *f;
    char *line=NULL,*s,*end;
    size_t cap=0;
    ssize_t len;
    int header=0,found=0;
    double energy=0;
    OMXStatus st=OMX_OK;
    if(!path || !out)return OMX_E_NULL;
    f=fopen(path,"rb");
    if(!f)return OMX_E_RANGE;
    while((len=getline(&line,&cap,f))!=-1){
        long md;
        if(len>1048576 || memchr(line,0,(size_t)len)){st=OMX_E_RANGE;break;}
        s=line;while(isspace((unsigned char)*s))++s;
        if(!strncmp(s,"Total energy (Hartree) at MD =",30)){
            if(header++){st=OMX_E_DUPLICATE;break;}
            errno=0;md=strtol(s+30,&end,10);
            if(errno || end==s+30 || md!=1){st=OMX_E_UNSUPPORTED;break;}
            while(isspace((unsigned char)*end))++end;
            if(*end){st=OMX_E_RANGE;break;}
        }else if(!strncmp(s,"Utot.",5) && isspace((unsigned char)s[5])){
            if(header!=1 || found++){st=OMX_E_GEOMETRY;break;}
            errno=0;energy=strtod(s+5,&end);
            if(errno || end==s+5 || !isfinite(energy)){st=OMX_E_RANGE;break;}
            while(isspace((unsigned char)*end))++end;
            if(*end){st=OMX_E_RANGE;break;}
        }
    }
    if(ferror(f) || header!=1 || found!=1)st=OMX_E_RANGE;
    free(line);if(fclose(f)!=0)st=OMX_E_RANGE;
    if(st==OMX_OK)*out=energy;
    return st;
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_run_metadata.inc"
#endif
