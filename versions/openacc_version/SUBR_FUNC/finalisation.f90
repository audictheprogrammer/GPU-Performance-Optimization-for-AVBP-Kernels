SUBROUTINE finalisation (grid)

  USE mod_grid, ONLY : grid_t, deallocate_grid
  USE mod_ngrad, ONLY : ngrad_finalize
  USE mod_readers, ONLY : error_count, total_check

  IMPLICIT NONE

  TYPE (grid_t), INTENT(INOUT) :: grid

  
  !$ACC EXIT DATA DELETE (grid%ielno, grid%bnd%snc, grid%data_n%w, grid%data_n%w_spec, grid%data_n%pressure, grid%data_n%temperature, grid%data_n%volninv)
  !$ACC EXIT DATA COPYOUT (grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)

  CALL ngrad_finalize ()
  CALL deallocate_grid (grid)
  IF (total_check /= 0) THEN
    PRINT *, "Error count:", error_count, "out of ", total_check, "checks"
    error_count = 0
    total_check = 0
  END IF
END SUBROUTINE
