module bgs
! --- information -----------------------------------------------------
!
!  Group communication (GATHER and SCATTER) routines
!
!  HISTORY
!     '99.10.05  H.Hasumi
!     '07.04.23  H.Hasumi
!     '07.09.25  H.Hasumi: from multi-category icedcoco3  
!     '12.10.08  M.kurogi: for COCO5.0
!
! ---------------------------------------------------------------------
  use zocdim, only : nx, ny, nz, nic, nxy, nxyg,              &
       &   nxdim, nydim, nzdim, nxgdim, nygdim,               &
       &   istr, iend, jstr, jend, kstr, kend,                &
       &   igstr, igend, jgstr, jgend, inodes, jnodes,        &
       &   nprocs, myrank, iroot, ijnode, ierr, mpi_comm_ogcm
  
  implicit none
#include "mpif.h"
  private
  public :: gather_2d, gather_id, gather_3d, gather_chk_sig, &
       &  scatter_2d, scatter_2d_int, scatter_sfc,           &
       &  scatter_id, scatter_3d, scatter_bdy
        
  integer, allocatable, save :: irstr(:), jrstr(:)
  integer, allocatable, save :: irend(:), jrend(:)
  integer, allocatable, save :: nsndc(:), nrcvc(:), ndisp(:)
  integer, save ::  ngsnd,  nsrcv

  real(8), allocatable, save :: buf(:,:,:), dummy(:)
  integer, allocatable, save :: ibuf(:,:), idumy(:)
  logical :: ofirst=.true.
contains

  subroutine gsset(ksize)
    implicit none
    integer, intent(in) :: ksize
    integer  ::   i, j, n

    if (ofirst) then
       ofirst=.false.
       allocate(irstr(0:nprocs-1))
       allocate(jrstr(0:nprocs-1))
       allocate(irend(0:nprocs-1))
       allocate(jrend(0:nprocs-1))
       allocate(nsndc(0:nprocs-1))
       allocate(nrcvc(0:nprocs-1))
       allocate(ndisp(0:nprocs-1))

       do j = 0, jnodes-1
          do i = 0, inodes-1
             n = j * inodes + i
             irstr(n) = igstr + i * nx
             irend(n) = irstr(n) + nx - 1
             jrstr(n) = jgstr + j * ny
             jrend(n) = jrstr(n) + ny - 1
          end do
       end do
       do n = ijnode, nprocs-1
          irstr(n) = 2
          irend(n) = 1
          jrstr(n) = 2
          jrend(n) = 1
       end do

       if (myrank == iroot) then
          allocate(idumy(nxyg+nprocs))
       else
          allocate(idumy(1))
       end if
       
       if (myrank >= ijnode) then
          allocate(ibuf(1, 1))
       else
          allocate(ibuf(nx, ny))
       end if
       ibuf = 0
       idumy= 0
    end if

    if (myrank >= ijnode) then
       ngsnd = 1
       nsrcv = 1
    else
       ngsnd = nxy*ksize
       nsrcv = nxy*ksize
    end if

    nsndc(:) = 1
    nrcvc(:) = 1
    nsndc(0:ijnode-1) = nxy*ksize
    nrcvc(0:ijnode-1) = nxy*ksize
    ndisp(0) = 0
    do n = 1, nprocs-1
       ndisp(n) = ndisp(n-1) + nsndc(n-1)
    end do
 
    n=1
    if(myrank == iroot) n=nxyg*ksize +nprocs
    if(allocated(dummy)) then
       if (size(dummy) <  n) deallocate(dummy)
    end if
    if(.not. allocated(dummy)) then
       allocate(dummy(n))
       dummy  = 0.d0
    end if

    n=1
    if(myrank < ijnode) n=nxy*ksize
    if(allocated(buf)) then
       if ( size(buf) < n )  deallocate(buf)
    end if
    if(.not. allocated(buf)) then
       if (myrank >= ijnode) then
          allocate(buf(1, 1, 1))
       else
          allocate(buf(nx, ny, ksize))
       end if
       buf = 0.d0
    end if

  end subroutine gsset

! =====================================================================
  subroutine gather_2d(qg, q)
    implicit none
    real(8), intent (in ) ::     q(nxdim, nydim)
    real(8), intent (out) ::    qg(nxgdim, nygdim)
    integer ::  i, j, ijg, n

    call gsset(1)
    
    if (myrank < ijnode) then
       buf(1:nx,1:ny,1) = q(istr:iend, jstr:jend)
    end if

    call mpi_gatherv(buf,   ngsnd,         mpi_real8,  &
         &           dummy, nrcvc,  ndisp, mpi_real8,  &
         &           iroot, mpi_comm_ogcm, ierr)

    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijg = ndisp(n)
          do j = jrstr(n), jrend(n)
             do i = irstr(n), irend(n)
                ijg = ijg + 1
                qg(i, j) = dummy(ijg)
             end do
          end do
       end do
    end if

    return
  end subroutine gather_2d
! =====================================================================
  subroutine gather_id(qg, q)
    implicit none
    real(8), intent(in ) ::    q(nxdim , nydim , 0:nic)
    real(8), intent(out) ::   qg(nxgdim, nygdim, 0:nic)

    integer :: i, j, k, n, ijkg

    call gsset(nic)
 
    if (myrank < ijnode) then
       buf(1:nx, 1:ny, 1:nic) = q(istr:iend, jstr:jend, 1:nic)
    end if

    call mpi_gatherv(buf,   ngsnd,         mpi_real8,  &
         &           dummy, nrcvc,  ndisp, mpi_real8,  &
         &           iroot, mpi_comm_ogcm, ierr)

    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijkg = ndisp(n)
          do k = 1, nic
             do j = jrstr(n), jrend(n)
                do i = irstr(n), irend(n)
                   ijkg = ijkg + 1
                   qg(i, j, k) = dummy(ijkg)
                end do
             end do
          end do
       end do
    end if

    return
  end subroutine gather_id
! =====================================================================
  subroutine gather_3d(qg, q)
    implicit none
    real(8), intent(in ) ::    q(nxdim , nydim , nzdim)
    real(8), intent(out) ::  qg(nxgdim, nygdim, nzdim)
    integer  ::   i, j, ijkg, k,  n
 
    call gsset(nz)
 
    if (myrank < ijnode) then
       buf(1:nx, 1:ny, 1:nz) = q(istr:iend, jstr:jend, kstr:kend)
    end if

    call mpi_gatherv(buf,   ngsnd,         mpi_real8, &
         &           dummy, nrcvc,  ndisp, mpi_real8, &
         &           iroot, mpi_comm_ogcm, ierr)

    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijkg = ndisp(n)
          do k = kstr, kend
             do j = jrstr(n), jrend(n)
                do i = irstr(n), irend(n)
                   ijkg = ijkg + 1
                   qg(i, j, k) = dummy(ijkg)
                end do
             end do
          end do
       end do
    end if

    return
  end subroutine gather_3d
! =====================================================================
  subroutine gather_chk_sig(qg, q, nsigmx)
    implicit none
    real(8), intent(in ) ::  q(nx         , ny         , nsigmx)
    real(8), intent(out) :: qg(igstr:igend, jgstr:jgend, nsigmx)
    integer, intent(in) :: nsigmx
    integer  ::   i, j, ijkg, k,  n

    call gsset(nsigmx)
 
    if (myrank < ijnode) then
       buf(1:nx, 1:ny, 1:nsigmx) = q(1:nx, 1:ny, 1:nsigmx)
    end if
 
    call mpi_gatherv(buf,   ngsnd,        mpi_real8,  &
         &           dummy, nrcvc, ndisp, mpi_real8,  &
         &           iroot, mpi_comm_ogcm, ierr)

    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijkg = ndisp(n)
          do k = 1, nsigmx
             do j = jrstr(n), jrend(n)
                do i = irstr(n), irend(n)
                   ijkg = ijkg + 1
                   qg(i, j, k) = dummy(ijkg)
                end do
             end do
          end do
       end do
    end if

    return
  end subroutine gather_chk_sig
! =====================================================================
  subroutine scatter_2d(q, qg)
    implicit none
    real(8), intent(out) ::      q(nxdim, nydim)
    real(8), intent(in ) ::    qg(nxgdim, nygdim)
    integer ::  i, j, ijg, n

    call gsset(1)
 
    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijg = ndisp(n)
          do j = jrstr(n), jrend(n)
             do i = irstr(n), irend(n)
                ijg = ijg + 1
                dummy(ijg) = qg(i, j)
             end do
          end do
       end do
    end if

    call mpi_scatterv(dummy, nsndc,  ndisp, mpi_real8, &
         &            buf,   nsrcv,         mpi_real8, &
         &            iroot, mpi_comm_ogcm, ierr)

    if (myrank < ijnode) then
       q(istr:iend, jstr:jend) = buf(1:nx, 1:ny,1)
    end if

    return
  end subroutine scatter_2d
! =====================================================================
  subroutine scatter_2d_int(iq, iqg)
    implicit none
    integer, intent(out) ::   iq(nxdim, nydim)
    integer, intent(in ) ::  iqg(nxgdim, nygdim) 
    integer ::  i, j, ijg, n

    call gsset(1)
 
    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijg = ndisp(n)
          do j = jrstr(n), jrend(n)
             do i = irstr(n), irend(n)
                ijg = ijg + 1
                idumy(ijg) = iqg(i, j)
             end do
          end do
       end do
    end if

    call mpi_scatterv(idumy,  nsndc,  ndisp, mpi_integer, &
         &            ibuf,   nsrcv,         mpi_integer, &
         &            iroot, mpi_comm_ogcm, ierr)

    if (myrank < ijnode) then
       do j = 1, ny
          do i = 1, nx
             iq(i+istr-1, j+jstr-1) = ibuf(i, j)
          end do
       end do
    end if

    return
  end subroutine scatter_2d_int
! =====================================================================
  subroutine scatter_id(q, qg)
    implicit none
    real(8), intent(out) ::    q(nxdim , nydim , 0:nic)
    real(8), intent(in ) ::   qg(nxgdim, nygdim, 0:nic)
    integer :: i, j, k, n, ijkg

    call gsset(nic)
   
    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijkg = ndisp(n)
          do k = 1, nic
             do j = jrstr(n), jrend(n)
                do i = irstr(n), irend(n)
                   ijkg = ijkg + 1
                   dummy(ijkg) = qg(i, j, k)
                end do
             end do
          end do
       end do
    end if

    call mpi_scatterv(dummy, nsndc,  ndisp, mpi_real8, &
         &            buf,   nsrcv,         mpi_real8, &
         &            iroot, mpi_comm_ogcm, ierr)

    if (myrank < ijnode) then
       q(istr:iend, jstr:jend, 1:nic) = buf(1:nx, 1:ny, 1:nic)
    end if

    return
  end  subroutine scatter_id
! =====================================================================
  subroutine scatter_3d(q, qg)
    implicit none
    real(8), intent(out) ::    q(nxdim , nydim , nzdim)
    real(8), intent(in ) ::  qg(nxgdim, nygdim, nzdim)
    integer  ::   i, j, ijkg, k,  n

    call gsset(nz)

    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijkg = ndisp(n)
          do k = kstr, kend
             do j = jrstr(n), jrend(n)
                do i = irstr(n), irend(n)
                   ijkg = ijkg + 1
                   dummy(ijkg) = qg(i, j, k)
                end do
             end do
          end do
       end do
    end if

    call mpi_scatterv(dummy, nsndc,  ndisp, mpi_real8,  &
         &            buf,   nsrcv,         mpi_real8,  &
         &            iroot, mpi_comm_ogcm, ierr)

    if (myrank < ijnode) then
       q(istr:iend, jstr:jend, kstr:kend) = buf(1:nx, 1:ny, 1:nz)
    end if

    return
  end subroutine scatter_3d
! =====================================================================
  subroutine scatter_sfc(q, qg)
    implicit none
    real(8), intent(out) ::    q(nx   , ny   )
    real(8), intent(in ) ::   qg(igstr:igend, jgstr:jgend)
    integer ::  i, j, ijg, n

    call gsset(1)
 
    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijg = ndisp(n)
          do j = jrstr(n), jrend(n)
             do i = irstr(n), irend(n)
                ijg = ijg + 1
                dummy(ijg) = qg(i, j)
             end do
          end do
       end do
    end if

    call mpi_scatterv(dummy, nsndc,  ndisp, mpi_real8, &
         &            buf,   nsrcv,         mpi_real8, &
         &            iroot, mpi_comm_ogcm, ierr)

    if (myrank < ijnode) then
       q(1:nx, 1:ny) = buf(1:nx, 1:ny, 1)
    end if

    return
  end subroutine scatter_sfc
! =====================================================================
  subroutine scatter_bdy(q, qg)
    implicit none
    real(8), intent(out) ::  q(nx         , ny         , kstr:kend)
    real(8), intent(in ) :: qg(igstr:igend, jgstr:jgend, kstr:kend)
    integer  ::   i, j, ijkg, k,  n

    call gsset(nz)
 
    if (myrank == iroot) then
       do n = 0, nprocs-1
          ijkg = ndisp(n)
          do k = kstr, kend
             do j = jrstr(n), jrend(n)
                do i = irstr(n), irend(n)
                   ijkg = ijkg + 1
                   dummy(ijkg) = qg(i, j, k)
                end do
             end do
          end do
       end do
    end if

    call mpi_scatterv(dummy, nsndc,  ndisp, mpi_real8,  &
         &            buf,   nsrcv,         mpi_real8,  &
         &            iroot, mpi_comm_ogcm, ierr)
 
    if (myrank < ijnode) then
       q(1:nx, 1:ny, kstr:kend) = buf(1:nx, 1:ny, 1:nz)
    end if

    return
  end  subroutine scatter_bdy
end module bgs
