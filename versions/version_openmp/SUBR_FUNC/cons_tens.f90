!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================

SUBROUTINE cons_tens ( nlen,neq,ndim,c,z1,z2 )
  !
  !***********************************************************************
  !
  !     Purpose:  Generic routine for calculating the product of
  !               a constant `c' and a tensor `z1'
  !
  !     Input:    The number of values `nlen', equations `neq'
  !               and dimensions `ndim';  the constant `c'
  !               and the tensor `z1'.
  !
  !     Output:   The product tensor `z2'.
  !
  !     Local:
  !
  !     Notes:
  !
  !     Authors:  M. Rudgyard
  !
  !     Checked:
  !
  !     Last modified: 23/11/94
  !                    16/12/2004 (M. Garcia)
  !
  !***********************************************************************
  !
    USE mod_param_defs
  
    IMPLICIT NONE
  
  ! IN/OUT
    INTEGER, INTENT (IN) :: nlen,neq,ndim
    REAL(pr), DIMENSION(1:nlen), INTENT ( IN ) :: c
    REAL(pr), DIMENSION(1:neq,1:ndim,1:nlen), INTENT ( IN ) :: z1
    REAL(pr), DIMENSION(1:neq,1:ndim,1:nlen), INTENT ( INOUT ) :: z2
  
  ! LOCAL
    INTEGER :: n,k
    !CHARACTER(LEN=strl) :: routine = "cons_tens"          !< Error subroutine

    !$omp target teams distribute parallel do COLLAPSE(2) 
    DO n = 1, nlen
      DO k = 1, neq
        z2(k,1,n) =  c(n) * z1(k,1,n)
        z2(k,2,n) =  c(n) * z1(k,2,n)
        z2(k,3,n) =  c(n) * z1(k,3,n)
      END DO
    END DO
  
  END SUBROUTINE cons_tens
