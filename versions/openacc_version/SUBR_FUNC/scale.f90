!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================

SUBROUTINE scale (iparam, nlen, array1, const, timer)
!
!***********************************************************************
!
!     Purpose:  Generic routine for calculating the product of
!               a constant `c' and a vector `array1'
!
!     Params :  A parameter `iparam' controls whether the output is
!               written into the array `array1' or `array2':
!                   0 -> write to the array `array1',
!                   1 -> write to the array `array2'.
!
!     Params :
!
!     Input:    The number of elements `nlen' of arrays `array1'
!               and `array2'; a constant `const'.
!
!     Output:   The array of scaled values `array1' or `array2'
!
!     Local:
!
!     Notes:
!
!     Authors:  T. Schoenfeld
!
!     Checked:
!
!     Last modified: 01/02/95
!
!***********************************************************************
!
  USE mod_param_defs
  USE mod_input_param_defs, ONLY: nw_scal, vl_scal
  USE MPI, ONLY : MPI_WTIME

  IMPLICIT NONE

! IN/OUT
  INTEGER :: iparam, nlen
  REAL(pr) :: const
  REAL(pr), DIMENSION(1:nlen) :: array1
  DOUBLE PRECISION :: timer

! LOCAL
  INTEGER :: n
  DOUBLE PRECISION :: t1, t2

  t1 = MPI_WTIME

  !$ACC PARALLEL LOOP GANG VECTOR PRESENT(array1)
  DO n=1, nlen
    array1(n) = array1(n) * const
  END DO

  t2 = MPI_WTIME
  timer = timer + (t2-t1)

END SUBROUTINE scale
