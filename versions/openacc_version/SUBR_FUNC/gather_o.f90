!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================

SUBROUTINE gather_o (nglen, nnode, neq, ndim, nvert, igather, ielob, z, zobj, timer)
!
!***********************************************************************
!
!     Purpose:  Generic routine for gathering tensor values to the
!               vertices of a generalized element of `nvert' objects.
!
!     Input:    The number of generalized elements `nglen',
!               tensors `nnode', equations `neq', space
!               dimensions `ndim', and vertices of the
!               element `nvert'; a parameter `igather' that
!               determines which kind of gather operation is
!               to be used  (put = 0, add = 1, subtract = 2,
!               max = 3, min = 4); the generalized element to
!               object (eg. node) pointer `ielob'; the tensor
!               `z' that is to be gathered from the objects.
!
!     Output:   The local values `zobj'.
!
!     Local:    ---
!
!     Notes:    The tensors zobj(1:nglen, 1:neq, 1:ndim, 1:nvert) and
!               z(1:nnode, 1:neq, 1:ndim) are stored locally as
!               zobj(1:nglen, 1:neq*ndim, 1:nvert) and
!               z(1:nnode, 1:neq*ndim).
!
!     Authors:  M. Rudgyard
!
!     Checked:
!
!     Last modified: 15/03/99
!
!***********************************************************************
!
  USE mod_param_defs
  USE mod_input_param_defs, ONLY: nw_gath, vl_gath
  USE MPI, ONLY : MPI_WTIME

  IMPLICIT NONE

! IN/OUT
  INTEGER :: nglen, nnode, neq, ndim, nvert, igather
  INTEGER :: ielob(1:nvert, 1:nglen)
  REAL(pr) :: z(1:neq*ndim, 1:nnode)
  REAL(pr) :: zobj(1:neq*ndim, 1:nvert, 1:nglen)
  DOUBLE PRECISION :: timer

! LOCAL
  INTEGER :: n, no, k, nproduct
  DOUBLE PRECISION :: t1, t2

  t1 = MPI_WTIME

  nproduct = neq * ndim

  !$ACC PARALLEL LOOP COLLAPSE(3) PRESENT (z, zobj, ielob) NUM_WORKERS(nw_gath) VECTOR_LENGTH(vl_gath)
  DO n=1, nglen
    DO no=1, nvert
      DO k=1, nproduct
        zobj(k, no, n) = z(k, ielob(no, n))
      END DO
    END DO
  END DO


  t2 = MPI_WTIME
  timer = timer + (t2-t1)

END SUBROUTINE gather_o
