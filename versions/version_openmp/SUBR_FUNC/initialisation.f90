SUBROUTINE initialisation ( grid)

  USE mod_ngrad,            ONLY: ngrad_initialize
  USE mod_readers,          ONLY: read_grid
  USE mod_grid,             ONLY: grid_t

  IMPLICIT NONE

  TYPE ( grid_t ), INTENT ( INOUT ) :: grid

  grid = read_grid()

  CALL ngrad_initialize ( MAX ( grid%neq, grid%neqs ),grid%ndim,grid%nvert_max, MAXVAL ( grid%nglength ) )

  !$omp target enter data map(to:grid%ielno,grid%bnd%snc,grid%data_n%w,grid%data_n%grad_w,grid%data_n%w_spec,grid%data_n%grad_w_spec)
  !$omp target enter data map(to:grid%data_n%pressure,grid%data_n%grad_pressure,grid%data_n%temperature,grid%data_n%grad_temperature,grid%data_n%volninv)
END SUBROUTINE initialisation
