SUBROUTINE initialisation_test (n_test)

  USE mod_param_defs
  USE mod_readers,          ONLY: data_dir, data_dir_size
  USE mod_input_param_defs, ONLY : tngrad, nw, vl

  IMPLICIT NONE

  INTEGER, INTENT (IN) :: n_test
    
  WRITE (6,'(1A12, 1I2)') "TEST: ", n_test

  SELECT CASE (n_test)
  CASE DEFAULT
    data_dir = "1000000/"
    data_dir_size = 8
    ! vl_gath = 32
    ! vl_grad = 64
    ! vl_scal = 1024
    ! vl_scat = 32
    ! nw_gath = 8
    ! nw_grad = 1
    ! nw_scal = 1
    ! nw_scat = 2
    nw = 1
    vl = 128
  END SELECT

  tngrad = zerod

END SUBROUTINE initialisation_test
