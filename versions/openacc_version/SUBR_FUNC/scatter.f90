!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================

SUBROUTINE scatter (nel, nval, neq, ndim, nobj, iscatter, ielob, zel, z)
!
!***********************************************************************
!
!     Purpose:  Generic routine for a scatter and add/subtract
!               of a single tensor values from each generalized
!               element.
!
!     Input:    The number of generalized elements `nel',
!               tensors `nval', equations `neq', space
!               dimensions `ndim' and vertices of the
!               element `nobj'; a parameter `iscatter' that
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
!     Notes:    The tensors zel(1:nel,1:neq,1:ndim) and
!               z(1:nval,1:neq,1:ndim) are stored locally as
!               zel(1:nel,1:neq*ndim) and z(1:nval,1:neq*ndim).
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
  USE mod_input_param_defs, ONLY: nw_scat,vl_scat

  IMPLICIT NONE

! IN/OUT
  INTEGER :: nel, nval, neq, ndim, nobj, iscatter
  INTEGER :: ielob(1:nobj, 1:nel)
  REAL(pr) :: z(1:neq*ndim, 1:nval)
  REAL(pr) :: zel(1:neq*ndim, 1:nel)

! LOCAL
  INTEGER :: n, k, no, nproduct
  INTEGER :: ipoint

  nproduct = neq * ndim

  !$ACC PARALLEL LOOP COLLAPSE(2) PRESENT (z, zel, ielob) PRIVATE(ipoint) NUM_WORKERS(nw_scat) VECTOR_LENGTH(vl_scat)
  DO n=1, nel
    DO no=1, nobj

      ipoint = ielob(no, n)

      !$ACC LOOP SEQ
      DO k=1, nproduct
        !$ACC ATOMIC
        z(k, ipoint) = z(k, ipoint) + zel(k, n)
      END DO

    END DO
  END DO

END SUBROUTINE scatter
