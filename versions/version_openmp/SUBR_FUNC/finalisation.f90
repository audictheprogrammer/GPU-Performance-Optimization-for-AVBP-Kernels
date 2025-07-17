SUBROUTINE finalisation ( grid )

  USE mod_grid, ONLY : grid_t, deallocate_grid
  USE mod_ngrad, ONLY : ngrad_finalize
  USE mod_readers, ONLY : number_error, number_verification

  IMPLICIT NONE

  TYPE ( grid_t ), INTENT ( INOUT ) :: grid

!!$OMP REQUIRES unified_shared_memory
  
!$omp target exit data map(delete:grid%ielno,grid%bnd%snc,grid%data_n%w,grid%data_n%w_spec,grid%data_n%pressure,grid%data_n%temperature,grid%data_n%volninv)
!$omp target exit data map(from:grid%data_n%grad_w,grid%data_n%grad_w_spec,grid%data_n%grad_pressure,grid%data_n%grad_temperature)
  CALL ngrad_finalize ()
  CALL deallocate_grid ( grid )
  IF ( number_verification /= 0 ) THEN
    PRINT *, "Nombre total d'erreurs :", number_error, "sur ", number_verification, "vérifications"
    number_error = 0
    number_verification = 0
  END IF
END SUBROUTINE
