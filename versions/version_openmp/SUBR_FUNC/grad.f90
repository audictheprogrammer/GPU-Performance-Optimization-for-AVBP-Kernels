!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================

SUBROUTINE grad ( grid,nlcell,neq,nvert,ivol,zc,snc,volc,gradzc )
  !
  !***********************************************************************
  !
  !     Purpose:  Generic routine for calculating element gradients in
  !               physical space.
  !
  !     Input:    The number of cells 'nlcell', equations 'neq',
  !               space dimensions 'ndim' and vertices of the
  !               element 'nvert'; a parameter 'ivol' that
  !               determines if we are to divide by the cell
  !               volumes or not 'ivol'; the nodal vectors
  !               'zc', the associated normals 'snc' and volumes
  !               'volc' for a set of cells.
  !
  !     Output:   The gradient 'gradzc' of the components of 'zc'.
  !
  !     Local:
  !
  !     Notes:
  !
  !     Author:   M. Rudgyard
  !
  !     Checked:
  !
  !     Last modified: 25/10/93
  !                    16/12/2004 (M. Garcia)
  !
  !***********************************************************************
  !
    USE mod_param_defs
    USE mod_grid, ONLY: grid_t
    USE mod_input_param_defs, ONLY: nw_grad,vl_grad
  
    IMPLICIT NONE
  
  ! IN/OUT
    TYPE(grid_t) :: grid
    INTEGER :: nlcell,neq,nvert,ivol
    REAL(pr), DIMENSION(1:neq,1:grid%nvert_max,1:nlcell) :: zc
    REAL(pr), DIMENSION(1:neq,1:grid%ndim,1:nlcell) :: gradzc
    REAL(pr), DIMENSION(1:grid%ndim,1:nvert,1:nlcell) :: snc
    REAL(pr), DIMENSION(1:nlcell) :: volc
  
  ! LOCAL
    INTEGER :: n,k,nv
    REAL(pr) :: sumx,sumy,sumz
    REAL(pr) :: volinv

!$omp target teams distribute parallel do collapse(2) private(sumx, sumy, sumz) 
    DO n = 1, nlcell
      DO k = 1, neq
        sumx = zero
        sumy = zero
        sumz = zero
        DO nv = 1, nvert
          sumx = sumx - zc(k, nv, n) * snc(1, nv, n)
          sumy = sumy - zc(k, nv, n) * snc(2, nv, n)
          sumz = sumz - zc(k, nv, n) * snc(3, nv, n)
        END DO
        gradzc(k, 1, n) = third * sumx
        gradzc(k, 2, n) = third * sumy
        gradzc(k, 3, n) = third * sumz
      END DO
    END DO
  
  END SUBROUTINE grad
