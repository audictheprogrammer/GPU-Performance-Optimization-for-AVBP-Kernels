MODULE mod_grid

  USE mod_type_defs, ONLY: data_n_t, bnd_t, deallocate_data_n, deallocate_bnd

  IMPLICIT NONE

  INTEGER, PARAMETER :: pr = selected_real_kind(15,307)

  TYPE grid_t

    INTEGER :: ndim, neq, neqs, neqfic, neq_tpf, ngroup, nnode, ncell, ntvert, ntvertd, nvert_max
    TYPE ( data_n_t ) :: data_n
    INTEGER, DIMENSION ( :, : ), ALLOCATABLE :: ngbegin
    INTEGER, DIMENSION ( : ), ALLOCATABLE :: nglength, ielno
    TYPE ( bnd_t ) :: bnd 
  END TYPE grid_t

CONTAINS

  SUBROUTINE deallocate_grid ( grid )
    IMPLICIT NONE
    TYPE ( grid_t ), INTENT (INOUT) :: grid
    
    CALL deallocate_data_n ( grid%data_n )
    DEALLOCATE ( grid%ngbegin )
    DEALLOCATE ( grid%nglength )
    DEALLOCATE ( grid%ielno )
    CALL deallocate_bnd ( grid%bnd )

  END SUBROUTINE deallocate_grid

END MODULE mod_grid

