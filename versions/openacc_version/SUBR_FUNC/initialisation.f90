SUBROUTINE initialisation (grid)

  USE mod_ngrad,            ONLY: ngrad_initialize
  USE mod_readers,          ONLY: read_grid
  USE mod_grid,             ONLY: grid_t

  IMPLICIT NONE

  TYPE (grid_t), INTENT(INOUT) :: grid

  grid = read_grid()

  CALL ngrad_initialize (MAX(grid%neq, grid%neqs), grid%ndim, grid%nvert_max, MAXVAL(grid%nglength))

END SUBROUTINE initialisation
