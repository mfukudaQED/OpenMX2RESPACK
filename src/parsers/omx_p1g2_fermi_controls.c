/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g2_fresh_window.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char *skip_space(char *p)
{
    while(*p && isspace((unsigned char)*p))++p;
    return p;
}

static int read_real(char **next,double *result)
{
    char *start=skip_space(*next),*end=NULL;
    double value;
    if(!*start || *start=='#')return 0;
    errno=0;
    value=strtod(start,&end);
    if(end==start || errno==ERANGE || !isfinite(value))
        return 0;
    *next=end;
    *result=value;
    return 1;
}

static int finished(char *next)
{
    next=skip_space(next);
    return !*next || *next=='#';
}

OMXStatus omx_p1g2_fresh_fermi_controls_read(
    const char *path,
    const OMXInputOpenMX *validated,
    OMXP1G2FreshFermiControls *output)
{
    OMXP1G2FreshFermiControls state={0};
    FILE *fp;
    char line[2048];
    OMXStatus st=OMX_OK;
    if(!path || !validated || !output)return OMX_E_NULL;
    if(validated->cwf_window_kind!=2 ||
       validated->cwf_window_value_count!=2 ||
       !validated->cwf_calc)
        return OMX_E_UNSUPPORTED;
    fp=fopen(path,"r");
    if(!fp)return OMX_E_RANGE;
    /* Exact native Input_std.c defaults, not synthetic guesses. */
    state.kbt0_ev=0.3;
    state.kbt1_ev=0.3;
    state.bound=1.0e-10;
    while(fgets(line,sizeof(line),fp)) {
        char *p=skip_space(line),*end=p;
        char keyword[96]={0};
        size_t len=0;
        if(!strchr(line,'\n') && !feof(fp)) {
            st=OMX_E_RANGE;goto done;
        }
        if(*p=='#' || !*p)continue;
        while(*end && !isspace((unsigned char)*end) &&
              *end!='#')++end;
        len=(size_t)(end-p);
        if(!len || len>=sizeof(keyword)) {
            st=OMX_E_RANGE;goto done;
        }
        memcpy(keyword,p,len);
        p=end;
        if(strcmp(keyword,"CWF.disentangling.smearing.kBT0")==0 ||
           strcmp(keyword,"CWF.disentangling.smearing.kBT1")==0) {
            st=OMX_E_UNSUPPORTED;goto done;
        }
        if(strcmp(keyword,"CWF.disentangling.smearing.kBT")==0) {
            double a,b;
            if(state.has_explicit_kbt ||
               !read_real(&p,&a) || !read_real(&p,&b) ||
               !finished(p) || a<=0.0 || b<=0.0) {
                st=OMX_E_RANGE;goto done;
            }
            state.kbt0_ev=a;state.kbt1_ev=b;
            state.has_explicit_kbt=1;
        } else if(strcmp(keyword,
                   "CWF.disentangling.smearing.bound")==0) {
            double a;
            if(state.has_explicit_bound ||
               !read_real(&p,&a) || !finished(p) ||
               a<0.0 || a>1.0) {
                st=OMX_E_RANGE;goto done;
            }
            state.bound=a;
            state.has_explicit_bound=1;
        }
    }
    if(ferror(fp))st=OMX_E_RANGE;
done:
    if(fclose(fp)!=0 && st==OMX_OK)st=OMX_E_RANGE;
    if(st==OMX_OK)*output=state;
    return st;
}
