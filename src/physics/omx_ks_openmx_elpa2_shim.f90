! Copyright (C) 2026 Masahiro Fukuda
! SPDX-License-Identifier: GPL-3.0-or-later

! Private singleton kernel; MPI lifecycle belongs to the C caller.
subroutine omx_elpa2_full_f(n,nb,comm,ctx,hermitian,hr,sr,cr,ee,se,info) bind(C)
  use iso_c_binding
  use mpi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  type,bind(C) :: pair
    real(c_double) :: re,im
  end type
  integer(c_int),value :: n,nb,comm,ctx,hermitian
  type(pair),intent(in) :: hr(*),sr(*)
  type(pair),intent(out) :: cr(*)
  real(c_double),intent(out) :: ee(n),se(n)
  integer(c_int),intent(out) :: info
  integer :: i,j,k,nev,rows,cols,ierr,stat,desc(9)
  complex(c_double_complex),allocatable :: h(:,:),s(:,:),z(:,:),tmp(:,:),q(:,:),ct(:,:)
  complex(c_double_complex),parameter :: one=(1.0_c_double,0.0_c_double),zero=(0.0_c_double,0.0_c_double)
  external :: elpa_solve_evp_complex_2stage_double_impl,pzgemm,descinit
  info=1
  if(storage_size(0)/=32.or.storage_size(0.0_c_double)/=64) return
  rows=MPI_COMM_NULL
  cols=MPI_COMM_NULL
  allocate(h(n,n),s(n,n),z(n,n),tmp(n,n),q(n,n),ct(n,n),stat=stat)
  if(stat/=0) return
  do i=1,n
    do j=1,n
      k=(i-1)*n+j
      h(i,j)=cmplx(hr(k)%re,hr(k)%im,kind=c_double)
      s(i,j)=cmplx(sr(k)%re,sr(k)%im,kind=c_double)
      if(hermitian/=0) then
        h(i,j)=0.5_c_double*h(i,j)+0.5_c_double*conjg(cmplx(hr((j-1)*n+i)%re,hr((j-1)*n+i)%im,kind=c_double))
        s(i,j)=0.5_c_double*s(i,j)+0.5_c_double*conjg(cmplx(sr((j-1)*n+i)%re,sr((j-1)*n+i)%im,kind=c_double))
      end if
    end do
  end do
  call MPI_Comm_split(comm,0,0,rows,ierr)
  if(ierr/=MPI_SUCCESS) goto 900
  call MPI_Comm_split(comm,0,0,cols,ierr)
  if(ierr/=MPI_SUCCESS) goto 900
  call descinit(desc,n,n,nb,nb,0,0,ctx,n,stat)
  if(stat/=0) goto 900
  nev=n
  z=zero
  se=0
  call elpa_solve_evp_complex_2stage_double_impl(n,nev,s,n,se,z,n,nb,n,rows,cols,comm)
  if(nev/=n.or.any(.not.ieee_is_finite(se)).or.any(se<=0)) goto 900
  do j=1,n
    z(:,j)=z(:,j)*(1.0_c_double/sqrt(se(j)))
  end do
  tmp=zero
  call pzgemm('N','N',n,n,n,one,h,1,1,desc,z,1,1,desc,zero,tmp,1,1,desc)
  h=zero
  call pzgemm('C','N',n,n,n,one,z,1,1,desc,tmp,1,1,desc,zero,h,1,1,desc)
  nev=n
  ee=0
  q=zero
  call elpa_solve_evp_complex_2stage_double_impl(n,nev,h,n,ee,q,n,nb,n,rows,cols,comm)
  if(nev/=n.or.any(.not.ieee_is_finite(ee))) goto 900
  ct=zero
  call pzgemm('T','T',n,n,n,one,q,1,1,desc,z,1,1,desc,zero,ct,1,1,desc)
  if(any(.not.ieee_is_finite(real(ct,kind=c_double))).or.any(.not.ieee_is_finite(aimag(ct)))) goto 900
  do i=1,n
    do j=1,n
      k=(i-1)*n+j
      cr(k)%re=real(ct(j,i),kind=c_double)
      cr(k)%im=aimag(ct(j,i))
    end do
  end do
  info=0
900 continue
  if(rows/=MPI_COMM_NULL) then
    call MPI_Comm_free(rows,ierr)
    if(ierr/=MPI_SUCCESS) info=1
  end if
  if(cols/=MPI_COMM_NULL) then
    call MPI_Comm_free(cols,ierr)
    if(ierr/=MPI_SUCCESS) info=1
  end if
end subroutine
