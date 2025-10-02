PROGRAM test
 
  USE mod_param_defs
  USE mod_readers, ONLY: check_grid, check_file_for_after, check_grid_after_ngrad, check_grid_after_cons_tens
  USE mod_grid, ONLY: grid_t
  USE mod_ngrad, ONLY: ngrad
  USE mod_save_values, ONLY: save_values
  USE MPI, ONLY : MPI_WTIME
  USE NVTX
 
  IMPLICIT NONE
 
  TYPE (grid_t) :: grid
  INTEGER :: kgroup, nvert, ng1, ng2, ng3, nglen
  DOUBLE PRECISION :: t1, t2, t3, t4, t5, t6, t7, t8, t9, t10
  DOUBLE PRECISION :: tfullngrad, tcons_tens, tngrad1, tngrad2, tngrad3, tngrad4
  INTEGER, PARAMETER :: NB_TEST_MAX = 1, ITER_MAX = 25
  CHARACTER (len = 32) :: arg
  INTEGER :: nb_test, uniti, nb_iter, argc, i, debug_mode = 0
  CHARACTER (len = 256) :: type_test

  ! User input.
    DO i = 1, COMMAND_ARGUMENT_COUNT()
      CALL GET_COMMAND_ARGUMENT(i, arg)
      IF (TRIM(arg) == '--debug') THEN
        debug_mode = 1
        EXIT
      ELSE IF (TRIM(arg) == '--debug-full') THEN
        debug_mode = 2
        EXIT
      END IF
    END DO

  DO nb_test=1, NB_TEST_MAX
    CALL initialisation_test(nb_test)
    t1  = zerod
    t2  = zerod
    t3  = zerod
    t4  = zerod
    t5  = zerod
    t6  = zerod
    t7  = zerod
    t8  = zerod
    t9  = zerod
    t10 = zerod

    tfullngrad = zerod
    tcons_tens = zerod

    tngrad1 = zerod
    tngrad2 = zerod
    tngrad3 = zerod
    tngrad4 = zerod

    DO nb_iter=1, ITER_MAX
      IF (nb_iter == 6) THEN
        t1  = zerod
        t2  = zerod
        t3  = zerod
        t4  = zerod
        t5  = zerod
        t6  = zerod
        t7  = zerod
        t8  = zerod
        t9  = zerod
        t10 = zerod

        tfullngrad = zerod
        tcons_tens = zerod

        tngrad1 = zerod
        tngrad2 = zerod
        tngrad3 = zerod
        tngrad4 = zerod
      END IF

      CALL nvtxStartRange("Initialisation")
      CALL initialisation (grid)
      CALL nvtxEndRange

      IF (nb_iter == 1) THEN
        !$ACC ENTER DATA COPYIN(grid%ielno, grid%bnd%snc, grid%data_n%w, grid%data_n%grad_w, grid%data_n%w_spec, grid%data_n%grad_w_spec)
        !$ACC ENTER DATA COPYIN(grid%data_n%pressure, grid%data_n%grad_pressure, grid%data_n%temperature, grid%data_n%grad_temperature, grid%data_n%volninv)
      ELSE 
        ! Since the initialisation is made on the CPU, we need to update the GPU before each iter.
        !$ACC UPDATE DEVICE(grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
      END IF
      
      IF (debug_mode > 0 .AND. nb_iter == 1) THEN
        CALL check_grid (grid, debug_mode)
        CALL check_file_for_after(debug_mode)
      END IF

      WRITE (*, *) "NGRAD 1"
      t1 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad1")
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, grid%neq, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w, grid%data_n%grad_w)
      END DO

      t2 = MPI_WTIME
      CALL nvtxEndRange
      tngrad1 = tngrad1 + (t2-t1)

      WRITE (*, *) "NGRAD 2"
      t3 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad2")
      
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, grid%neqs, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w_spec, grid%data_n%grad_w_spec)
      END DO

      t4 = MPI_WTIME
      CALL nvtxEndRange
      tngrad2 = tngrad2 + (t4-t3)

      WRITE (*, *) "NGRAD 3"
      t5 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad3")
      
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%pressure, grid%data_n%grad_pressure)
      END DO
      
      t6 = MPI_WTIME
      CALL nvtxEndRange
      tngrad3 = tngrad3 + (t6-t5)

      WRITE (*, *) "NGRAD 4"
      t7 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad4")
      
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%temperature, grid%data_n%grad_temperature)
      END DO
      
      CALL nvtxEndRange
      t8 = MPI_WTIME
      tngrad4 = tngrad4 + (t8-t7)
      tfullngrad = tfullngrad + (t8-t1)

      IF (DEBUG_MODE > 0) THEN
        !$ACC UPDATE SELF (grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
        CALL check_grid_after_ngrad (grid, debug_mode)
      END IF

      t9 = MPI_WTIME
      CALL nvtxStartRange("Computation of cons_tens")

      CALL cons_tens (grid%nnode, grid%neq, grid%ndim, grid%data_n%volninv, grid%data_n%grad_w, grid%data_n%grad_w)
      CALL cons_tens (grid%nnode, 1, grid%ndim, grid%data_n%volninv, grid%data_n%grad_pressure, grid%data_n%grad_pressure)
      CALL cons_tens (grid%nnode, 1, grid%ndim, grid%data_n%volninv, grid%data_n%grad_temperature, grid%data_n%grad_temperature)
      CALL cons_tens (grid%nnode, grid%neqs, grid%ndim, grid%data_n%volninv, grid%data_n%grad_w_spec, grid%data_n%grad_w_spec)

      CALL nvtxEndRange
      t10 = MPI_WTIME
      tcons_tens = tcons_tens + (t10-t9)

      IF (DEBUG_MODE > 0) THEN
        !$ACC UPDATE SELF (grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
        CALL check_grid_after_cons_tens (grid, debug_mode)
      END IF

    END DO

    ! Printing the number of FLOP and MEMOP.
    WRITE (*, *) ">>> Printing the number of FLOP and MEMOP ..."
    WRITE (*, *) "-> 1SUM FLOP:", 3*(grid%ncell * grid%ndim * grid%neq * grid%nvert_max) + 2*(grid%ncell * grid%ndim * grid%neq)
    WRITE (*, *) "-> 1SUM MEM:", 7*(grid%ncell * grid%ndim * grid%neq * grid%nvert_max) + (grid%ncell * grid%ndim * grid%neq)
    WRITE (*, *) "-> 2SUM FLOP:", 3*(grid%ncell * grid%ndim * grid%neqs * grid%nvert_max) + 2*(grid%ncell * grid%ndim * grid%neqs)
    WRITE (*, *) "-> 2SUM MEM:", 7*(grid%ncell * grid%ndim * grid%neqs * grid%nvert_max) + (grid%ncell * grid%ndim * grid%neqs)
    WRITE (*, *) "-> 3SUM FLOP:", 3*(grid%ncell * grid%ndim * 1 * grid%nvert_max) + 2*(grid%ncell * grid%ndim * 1)
    WRITE (*, *) "-> 3SUM MEM:", 7*(grid%ncell * grid%ndim * 1 * grid%nvert_max) + (grid%ncell * grid%ndim * 1)
    WRITE (*, *) "-> 4SUM FLOP:", 3*(grid%ncell * grid%ndim * 1 * grid%nvert_max) + 2*(grid%ncell * grid%ndim * 1)
    WRITE (*, *) "-> 4SUM MEM:", 7*(grid%ncell * grid%ndim * 1 * grid%nvert_max) + (grid%ncell * grid%ndim * 1)
    WRITE (*, *) ""

    
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "ITER MAX - 5 : ", ITER_MAX - 5
    WRITE (6, *) "Time total", (tfullngrad + tcons_tens) / (ITER_MAX - 5)
    WRITE (6, *) "    "
    WRITE (6, *) "Time fullngrad", tfullngrad / (ITER_MAX - 5)
    WRITE (6, *) "Time cons_tens", tcons_tens / (ITER_MAX - 5)
    WRITE (6, *) "    "
    WRITE (6, *) "Time ngrad1   : ", tngrad1 / (ITER_MAX - 5)
    WRITE (6, *) "Time ngrad2   : ", tngrad2 / (ITER_MAX - 5)
    WRITE (6, *) "Time ngrad3   : ", tngrad3 / (ITER_MAX - 5)
    WRITE (6, *) "Time ngrad4   : ", tngrad4 / (ITER_MAX - 5)
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "

    type_test="default"
    CALL finalisation (grid)
  END DO

END PROGRAM test
