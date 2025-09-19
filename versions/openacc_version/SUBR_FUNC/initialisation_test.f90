SUBROUTINE initialisation_test (n_test)

  USE mod_param_defs
  USE mod_readers,          ONLY: data_dir, data_dir_size
  ! USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat, nw, vl
  USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat, vl_gath, vl_grad, vl_scal, vl_scat, nw_gath, nw_grad, nw_scal, nw_scat

  IMPLICIT NONE

  INTEGER, INTENT (IN) :: n_test
    
  write(6,'(1A12, 1I2)') "TEST: ", n_test

  SELECT CASE (n_test)
  CASE DEFAULT
    data_dir = "1000000/"
    data_dir_size = 8

    ! Setting parameters: num_workers and vector_length.
    nw_gath = 8
    vl_gath = 32
    nw_grad = 1
    vl_grad = 64
    nw_scal = 1
    vl_scal = 1024
    nw_scat = 2
    vl_scat = 128
  END SELECT

END SUBROUTINE initialisation_test
