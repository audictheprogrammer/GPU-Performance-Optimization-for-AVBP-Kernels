!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================

SUBROUTINE scatter (nglen, nnode, neq, ndim, nvert, iscatter, ielob, zel, z)
!
!***********************************************************************
!
!     Purpose:  Generic routine for a scatter and add/subtract
!               of a single tensor values from each generalized
!               element.
!
!     Input:    The number of generalized elements `nglen',
!               tensors `nnode', equations `neq', space
!               dimensions `ndim' and vertices of the
!               element `nvert'; a parameter `iscatter' that
!               determines which kind of scatter operation is
!               to be used  ( put = 0, add = 1, subtract = 2,
!               max = 3, min = 4 ); the generalized element to
!               object (eg. node) pointer `ielob'; the element
!               tensor `zel' that is to be scattered to the
!               objects.
!
!     Output:   The object values `z'.
!
!     Local:    ---
!
!     Notes:    The tensors zel(1:nglen,1:neq,1:ndim) and
!               z(1:nnode,1:neq,1:ndim) are stored locally as
!               zel(1:nglen,1:neq*ndim) and z(1:nnode,1:neq*ndim).
!
!     Authors:  M. Rudgyard  P. Buirey
!
!     Checked:
!
!     Last modified: 15/03/99
!
!***********************************************************************
!
  USE mod_param_defs
  USE mod_input_param_defs, ONLY: nw_scat, vl_scat

  IMPLICIT NONE

! IN/OUT
  INTEGER :: nglen, nnode, neq, ndim, nvert, iscatter
  INTEGER :: ielob(1:nvert, 1:nglen)
  REAL(pr) :: z(1:neq*ndim, 1:nnode)
  REAL(pr) :: zel(1:neq*ndim, 1:nglen)

! LOCAL
  INTEGER :: n, k, no, nproduct

  nproduct = neq * ndim
  !$ACC PARALLEL LOOP COLLAPSE(3) PRESENT (z, zel, ielob) NUM_WORKERS(nw_scat) VECTOR_LENGTH(vl_scat)
  DO n=1, nglen
    DO no=1, nvert
      DO k=1, nproduct
        !$ACC ATOMIC UPDATE
        z(k, ielob(no, n)) = z(k, ielob(no, n)) + zel(k, n)
      END DO
    END DO
  END DO


END SUBROUTINE scatter
