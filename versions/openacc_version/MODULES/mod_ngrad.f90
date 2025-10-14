!--------------------------------------------------------------------------------------------------
!     Copyright (c) CERFACS (all rights reserved)
!--------------------------------------------------------------------------------------------------
!     FILE ngrad.f90
!>    @file    ngrad.f90
!!    @details Generic routine for calculating nodal gradients 'grad_array' of any array 'array'
!!             for 'neq' equations.
!!    @authors T. Schoenfeld
!!    @date    ??
!!    @since   ??
!--------------------------------------------------------------------------------------------------

!--------------------------------------------------------------------------------------------------
!     MODULE mod_ngrad
!>    @details Generic routine for calculating nodal gradients 'grad_array' of any array 'array'
!!             for 'neq' equations.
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
!!             for 'neq' equations.
!!    @authors T. Schoenfeld
!!    @date    ??
!!    @param [in]  neq
!!    @param [in]  nvert
!!    @param [in]  nglen
!!    @param [in]  ielno
!!    @param [in]  snc
!!    @param [in]  array
!!    @param [out] grad_array
!!    @note  The local arrays 'array_c_nv' and 'grad_array_c' are allocated with a fixed size 'ncgroup'
!!           (=maximum size of a group of cells). They are not reallocated if 'nglen' < 'ncgroup' (last group).
!--------------------------------------------------------------------------------------------------
  SUBROUTINE ngrad (grid, neq, nvert, nglen, ielno, snc, array, grad_array, gather_timer, grad_timer, scale_timer, scatter_timer)


    USE mod_grid, ONLY: grid_t
    USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat
    USE MPI, ONLY : MPI_WTIME

    IMPLICIT NONE
!   IN/OUT
    TYPE(grid_t) :: grid
    INTEGER, INTENT(IN) :: neq
    INTEGER, INTENT(IN) :: nvert
    INTEGER, INTENT(IN) :: nglen
    INTEGER, INTENT(IN) :: ielno(1:nglen*nvert)
    REAL(pr), INTENT(IN) :: snc(1:nglen*grid%ndim*nvert)
    REAL(pr), INTENT(IN) :: array(1:grid%nnode*neq)
    REAL(pr), INTENT(OUT) :: grad_array(1:grid%nnode*neq*grid%ndim)
    REAL(pr), INTENT(INOUT) :: gather_timer, grad_timer, scale_timer, scatter_timer

!   LOCAL
    DOUBLE PRECISION :: t1, t2
    REAL(pr) :: scale1
    REAL(pr), DIMENSION(1:nglen) :: volc

    t1 = MPI_WTIME
    CALL gather_o (nglen, grid%nnode, neq, 1, nvert, 0, ielno, array, array_c_nv, gather_timer)
    t2 = MPI_WTIME
    tgath = tgath + t2 - t1
    WRITE(*,*) "GATHER"
    WRITE(*,*) "Iter-based BW (GB/s):", ((neq * nvert * nglen) * 2.5) / 1.0d9 / (t2-t1) * 8, "GB/s"
    WRITE(*,*) "Size-based BW (GB/s):", ((neq * 1 * nvert * nglen) + (neq * 1 * grid%nnode) + (nvert * nglen) / 2) / 1.0d9 / (t2-t1) * 8, "GB/s"

    t1 = MPI_WTIME
    CALL grad (grid, nglen, neq, nvert, 0, array_c_nv, snc, volc, grad_array_c, grad_timer)
    t2 = MPI_WTIME
    tgrad = tgrad + t2 - t1
    WRITE(*,*) "GRAD"
    WRITE(*,*) "Iter-based BW (GB/s):", ((neq * nvert * nglen) * 4 + (neq * nglen) * 3) / 1.0d9 / (t2-t1) * 8, "GB/s"
    WRITE(*,*) "Size-based BW (GB/s):", ((neq * nvert * nglen) + (grid%ndim * nvert * nglen) + (neq * grid%ndim * nglen)) / 1.0d9 / (t2-t1) * 8, "GB/s"

    scale1 = one / nvert
    t1 = MPI_WTIME
    CALL scale (0, nglen*neq*grid%ndim, grad_array_c, scale1, scale_timer)
    t2 = MPI_WTIME
    tscal = tscal + t2 - t1
    WRITE(*,*) "SCALE"
    WRITE(*,*) "Iter-based BW (GB/s):", ((neq * nglen * grid%ndim) * 2) / 1.0d9 / (t2-t1) * 8, "GB/s"
    WRITE(*,*) "Size-based BW (GB/s):", ((neq * nglen * grid%ndim) * 2) / 1.0d9 / (t2-t1) * 8, "GB/s"

    t1 = MPI_WTIME
    CALL scatter (nglen, grid%nnode, neq, grid%ndim, nvert, 1, ielno, grad_array_c, grad_array, scatter_timer)
    t2 = MPI_WTIME
    tscat = tscat + t2 - t1
    WRITE(*,*) "SCATTER"
    WRITE(*,*) "Iter-based BW (GB/s):", ((neq * nvert * nglen * grid%ndim) * 3.5) / 1.0d9 / (t2-t1) * 8, "GB/s"
    WRITE(*,*) "Size-based BW (GB/s):", ((neq * grid%ndim * grid%nnode) * 2 + (1 * grid%ndim * nglen) + (nvert * nglen) / 2) / 1.0d9 / (t2-t1) * 8, "GB/s"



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
