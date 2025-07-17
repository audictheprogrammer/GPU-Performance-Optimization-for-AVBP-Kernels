!--------------------------------------------------------------------------------------------------
!     Copyright (c) CERFACS (all rights reserved)
!--------------------------------------------------------------------------------------------------
!     FILE ngrad.f90
!>    @file    ngrad.f90
!!    @details Generic routine for calculating nodal gradients 'grad_array' of any array 'array'
!!             for 'n_eq' equations.
!!    @authors T. Schoenfeld
!!    @date    ??
!!    @since   ??
!--------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
!     MODULE mod_ngrad
!>    @details Generic routine for calculating nodal gradients 'grad_array' of any array 'array'
!!             for 'n_eq' equations.
!!    @authors O. Vermorel
!!    @date    04-07-2013
!--------------------------------------------------------------------------------------------------
MODULE mod_ngrad

  USE mod_param_defs

  IMPLICIT NONE

  REAL(pr), DIMENSION(:, :, :), ALLOCATABLE :: array_c_nv
  REAL(pr), DIMENSION(:, :, :), ALLOCATABLE :: grad_array_c

  INTEGER :: nalloc = 0
  LOGICAL :: first_call = .TRUE.

  CONTAINS


!--------------------------------------------------------------------------------------------------
!     SUBROUTINE ngrad
!>    @details Generic routine for calculating nodal gradients 'grad_array' of any array 'array'
!!             for 'n_eq' equations.
!!    @authors T. Schoenfeld
!!    @date    ??
!!    @param [in]  n_eq
!!    @param [in]  nvert
!!    @param [in]  nglen
!!    @param [in]  ielno
!!    @param [in]  snc
!!    @param [in]  array
!!    @param [out] grad_array
!!    @note  The local arrays 'array_c_nv' and 'grad_array_c' are allocated with a fixed size 'ncgroup'
!!           (=maximum size of a group of cells). They are not reallocated if 'nglen' < 'ncgroup' (last group).
!--------------------------------------------------------------------------------------------------
  SUBROUTINE ngrad (grid, n_eq, nvert, nglen, ielno, snc, array, grad_array)


    USE mod_grid, ONLY: grid_t
    USE mod_input_param_defs, ONLY : tngrad, nw, vl
    USE MPI, ONLY : MPI_WTIME

    IMPLICIT NONE
!   IN/OUT
    TYPE(grid_t) :: grid
    INTEGER, INTENT(IN) :: n_eq
    INTEGER, INTENT(IN) :: nvert
    INTEGER, INTENT(IN) :: nglen
    INTEGER, INTENT(IN) :: ielno(1:nglen * nvert)
    REAL(pr), INTENT(IN) :: snc(1:grid%ndim, 1:nvert, 1:nglen)
    REAL(pr), INTENT(IN) :: array(1:n_eq, 1:grid%nnode)
    REAL(pr), INTENT(OUT) :: grad_array(1:grid%nnode * n_eq * grid%ndim)

    ! LOCAL
    DOUBLE PRECISION :: t1, t2
    REAL(pr) :: scale1
    REAL(pr), DIMENSION(1:nglen) :: volc
    INTEGER :: n, no, k, nv
    INTEGER :: ipoint
    REAL(pr) :: sumx, sumy, sumz
    REAL(pr) :: volinv

    t1 = MPI_WTIME
    scale1 = one / nvert
    !$ACC PARALLEL LOOP COLLAPSE(2) GANG VECTOR PRESENT(array, array_c_nv, ielno, snc, grad_array_c, grad_array) PRIVATE(ipoint, sumx, sumy, sumz)
    DO n=1, nglen
      DO k=1, n_eq
        
        ! Gather
        !$ACC LOOP SEQ
        DO nv=1, nvert
          ipoint = ielno(nv + (n-1) * nvert)
          array_c_nv(k + (nv-1) * n_eq + (n-1) * n_eq * nvert) = array(k, ipoint)
        END DO

        ! Gradient
        sumx = zero
        sumy = zero
        sumz = zero

        !$ACC LOOP SEQ
        DO nv = 1, nvert
          sumx = sumx - array_c_nv(k + (nv-1) * n_eq + (n-1) * n_eq * nvert) * snc(1, nv, n)
          sumy = sumy - array_c_nv(k + (nv-1) * n_eq + (n-1) * n_eq * nvert) * snc(2, nv, n)
          sumz = sumz - array_c_nv(k + (nv-1) * n_eq + (n-1) * n_eq * nvert) * snc(3, nv, n)
        END DO

        grad_array_c(k + (1-1) * n_eq + (n-1) * n_eq * grid%ndim) = third * sumx
        grad_array_c(k + (2-1) * n_eq + (n-1) * n_eq * grid%ndim) = third * sumy
        grad_array_c(k + (3-1) * n_eq + (n-1) * n_eq * grid%ndim) = third * sumz

        ! Scale
        !$ACC LOOP SEQ
        DO no=1, grid%ndim
          grad_array_c(k + (no-1) * n_eq + (n-1) * n_eq * grid%ndim) = grad_array_c(k + (no-1) * n_eq + (n-1) * n_eq * grid%ndim) * scale1
        END DO

        ! Scatter
        !$ACC LOOP SEQ PRIVATE(ipoint)
        DO nv=1, nvert
          ipoint = ielno(nv + (n-1) * nvert)
          !$ACC LOOP SEQ
          DO no=1, grid%ndim
            !$ACC ATOMIC
            grad_array(k + (no-1) * n_eq + (ipoint - 1) * n_eq * grid%ndim) = grad_array(k + (no-1) * n_eq + (ipoint - 1) * n_eq * grid%ndim) + grad_array_c(k + (no-1) * n_eq + (n-1) * n_eq * grid%ndim)
          END DO
        END DO
        
      END DO
    END DO
    !$ACC END PARALLEL

    t2 = MPI_WTIME
    tngrad = tngrad + t2 - t1


  END SUBROUTINE ngrad


!--------------------------------------------------------------------------------------------------
!     SUBROUTINE ngrad_alloc
!>    @brief   Allocate the local arrays at the beginning of a computation (before the temporal loop).
!!    @authors O. Vermorel
!!    @date    04-07-2013
!--------------------------------------------------------------------------------------------------
  SUBROUTINE ngrad_alloc (neq, ndim, nobj, nel)

    IMPLICIT NONE

!   IN
    INTEGER, INTENT (IN) :: neq, ndim, nobj, nel
    ALLOCATE (array_c_nv (neq, nobj, nel))
    ALLOCATE (grad_array_c (neq, ndim, nel))
!   Allocate memory
!    CALL alloc (grid%list_array, array_c_nv, "array_c_nv"//sep//routine, nalloc, grid%nvert_max, ncgroup)
!    CALL alloc (grid%list_array, grad_array_c, "grad_array_c"//sep//routine, nalloc, ndim, ncgroup)
    !$ACC ENTER DATA CREATE (array_c_nv, grad_array_c)

  END SUBROUTINE ngrad_alloc


!--------------------------------------------------------------------------------------------------
!     SUBROUTINE ngrad_dealloc
!>    @brief   Deallocate the local arrays at the end of a computation (after the temporal loop).
!!    @authors O. Vermorel
!!    @date    04-07-2013
!--------------------------------------------------------------------------------------------------
  SUBROUTINE ngrad_dealloc ()

    IMPLICIT NONE

    !$ACC EXIT DATA DELETE (array_c_nv, grad_array_c)
    DEALLOCATE (array_c_nv)
    DEALLOCATE (grad_array_c)
!   Deallocate memory
!    CALL dealloc (grid%list_array, array_c_nv, "array_c_nv"//sep//routine)
!    CALL dealloc (grid%list_array, grad_array_c, "grad_array_c"//sep//routine)


  END SUBROUTINE ngrad_dealloc



!--------------------------------------------------------------------------------------------------
!     SUBROUTINE ngrad_finalize
!>    @brief   Routine for finalizing ngrad.
!!             Must be called after the last call to ngrad.
!!    @authors O. Vermorel
!!    @date    04-07-2013
!--------------------------------------------------------------------------------------------------
  SUBROUTINE ngrad_finalize ()

    IMPLICIT NONE

    IF (.NOT. first_call) THEN
      nalloc = 0
      CALL ngrad_dealloc ()
      first_call = .TRUE.
    END IF


  END SUBROUTINE ngrad_finalize


!--------------------------------------------------------------------------------------------------
!     SUBROUTINE ngrad_initialize
!>    @brief   Routine for initiliazing ngrad.
!!             Must be called before any call to ngrad.
!!    @authors O. Vermorel
!!    @date    04-07-2013
!--------------------------------------------------------------------------------------------------
  SUBROUTINE ngrad_initialize (neq, ndim, nobj, nel)

    IMPLICIT NONE

!   IN/OUT
    INTEGER, INTENT (IN) :: neq, ndim, nobj, nel

    IF (first_call) THEN
      nalloc = neq
      CALL ngrad_alloc (neq, ndim, nobj, nel)
      first_call = .FALSE.
    END IF


  END SUBROUTINE ngrad_initialize


END MODULE mod_ngrad
