/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_PRIVATE_SCRATCH_H
#define OMX_PRIVATE_SCRATCH_H

/* Include after defining POSIX.1-2008 / XSI feature macros, before use.
 * Never delegate temporary-file placement to libc's shared default. */
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static inline int omx_scratch_directory(char resolved[PATH_MAX])
{
    const char *dir=getenv("TMPDIR");
    struct stat sb;
    if(!dir || !*dir)dir=".";
    if(!resolved || !realpath(dir,resolved))return 0;
    /* Check canonical paths, including symlinks into shared areas. */
    if(!strcmp(resolved,"/tmp") || !strncmp(resolved,"/tmp/",5) ||
       !strcmp(resolved,"/var/tmp") || !strncmp(resolved,"/var/tmp/",9) ||
       !strcmp(resolved,"/dev/shm") || !strncmp(resolved,"/dev/shm/",9) ||
       stat(resolved,&sb)!=0 || !S_ISDIR(sb.st_mode) ||
       sb.st_uid!=geteuid() || (sb.st_mode & (S_IWGRP|S_IWOTH))){
        errno=EACCES;return 0;
    }
    return 1;
}

static inline int omx_scratch_template(char *path,size_t capacity,
                                       const char *basename)
{
    char resolved[PATH_MAX];
    int n;
    if(!path || !capacity || !basename || strchr(basename,'/') ||
       !omx_scratch_directory(resolved))return 0;
    n=snprintf(path,capacity,"%s/%s",resolved,basename);
    return n>=0 && (size_t)n<capacity;
}

static inline FILE *omx_scratch_stream(void)
{
    char path[PATH_MAX];
    FILE *f;
    int fd,saved;
    if(!omx_scratch_template(path,sizeof(path),".omx-scratch-XXXXXX"))return NULL;
    fd=mkstemp(path);
    if(fd<0)return NULL;
    /* The inode remains usable until fclose; no named payload is retained. */
    if(unlink(path)!=0){saved=errno;close(fd);errno=saved;return NULL;}
    f=fdopen(fd,"w+b");
    if(!f){saved=errno;close(fd);errno=saved;}
    return f;
}
#endif
