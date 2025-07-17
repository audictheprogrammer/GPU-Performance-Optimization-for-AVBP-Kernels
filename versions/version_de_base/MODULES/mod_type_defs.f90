MODULE mod_type_defs

  USE mod_param_defs

IMPLICIT NONE

  TYPE data_n_t
    REAL(pr), DIMENSION(:,:), ALLOCATABLE :: w
    REAL(pr), DIMENSION(:,:,:), ALLOCATABLE :: grad_w
    REAL(pr), DIMENSION(:,:), ALLOCATABLE :: w_spec
    REAL(pr), DIMENSION(:,:,:), ALLOCATABLE :: grad_w_spec
    REAL(pr), DIMENSION(:), ALLOCATABLE :: pressure
    REAL(pr), DIMENSION(:,:), ALLOCATABLE :: grad_pressure
    REAL(pr), DIMENSION(:), ALLOCATABLE :: temperature
    REAL(pr), DIMENSION(:,:), ALLOCATABLE :: grad_temperature
    REAL(pr), DIMENSION(:), ALLOCATABLE :: volninv
  END TYPE data_n_t

  TYPE bnd_t
    REAL(pr), DIMENSION(:), ALLOCATABLE :: snc
  END TYPE bnd_t

CONTAINS

  SUBROUTINE deallocate_data_n ( data_n )

    IMPLICIT NONE

    TYPE ( data_n_t ), INTENT ( INOUT ) :: data_n

    DEALLOCATE ( data_n%w )
    DEALLOCATE ( data_n%grad_w )
    DEALLOCATE ( data_n%w_spec )
    DEALLOCATE ( data_n%grad_w_spec )
    DEALLOCATE ( data_n%pressure )
    DEALLOCATE ( data_n%grad_pressure )
    DEALLOCATE ( data_n%temperature )
    DEALLOCATE ( data_n%grad_temperature )
    DEALLOCATE ( data_n%volninv )

  END SUBROUTINE deallocate_data_n

  SUBROUTINE deallocate_bnd ( bnd )

    IMPLICIT NONE

    TYPE ( bnd_t ), INTENT ( INOUT ) :: bnd

    DEALLOCATE ( bnd%snc )

  END SUBROUTINE deallocate_bnd

END MODULE mod_type_defs
