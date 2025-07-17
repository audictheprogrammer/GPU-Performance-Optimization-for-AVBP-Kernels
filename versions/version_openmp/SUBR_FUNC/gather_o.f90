!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================
!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================

SUBROUTINE gather_o ( nel,nval,neq,ndim,nobj,igather,ielob,z,zobj )
  !
  !***********************************************************************
  !
  !     Purpose:  Generic routine for gathering tensor values to the
  !               vertices of a generalized element of `nobj' objects.
  !
  !     Input:    The number of generalized elements `nel',
  !               tensors `nval', equations `neq', space
  !               dimensions `ndim', and vertices of the
  !               element `nobj'; a parameter `igather' that
  !               determines which kind of gather operation is
  !               to be used  ( put = 0, add = 1, subtract = 2,
  !               max = 3, min = 4 ); the generalized element to
  !               object (eg. node) pointer `ielob'; the tensor
  !               `z' that is to be gathered from the objects.
  !
  !     Output:   The local values `zobj'.
  !
  !     Local:    ---
  !
  !     Notes:    The tensors zobj(1:nel,1:neq,1:ndim,1:nobj) and
  !               z(1:nval,1:neq,1:ndim) are stored locally as
  !               zobj(1:nel,1:neq*ndim,1:nobj) and
  !               z(1:nval,1:neq*ndim).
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
    USE mod_input_param_defs, ONLY: nw_gath,vl_gath
  
    IMPLICIT NONE
  
  ! IN/OUT
    INTEGER :: nel,nval,neq,ndim,nobj,igather
    INTEGER :: ielob(1:nobj,1:nel)
    REAL(pr) :: z(1:neq*ndim,1:nval)
    REAL(pr) :: zobj(1:neq*ndim,1:nobj,1:nel)
  
  ! LOCAL
    INTEGER :: n,no,k,nproduct
    INTEGER :: ipoint

    nproduct = neq * ndim
  
    ! Offload non-ordered operations to GPU
    !$omp target teams distribute parallel do simd collapse(2) private(ipoint) 
    DO n = 1, nel
      DO no = 1, nobj
        ipoint = ielob(no, n)
        DO k = 1, nproduct
          zobj(k, no, n) = z(k, ipoint)
        END DO
      END DO
    END DO

  END SUBROUTINE gather_o
