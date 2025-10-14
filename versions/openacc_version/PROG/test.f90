PROGRAM test
 
  USE mod_param_defs
  USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat
  USE mod_readers, ONLY: check_grid, check_file_for_after, check_grid_after_ngrad, check_grid_after_cons_tens
  USE mod_grid, ONLY: grid_t
  USE mod_ngrad, ONLY: ngrad
  USE mod_save_values, ONLY: save_values
  USE MPI, ONLY : MPI_WTIME
  USE NVTX
 
  IMPLICIT NONE
 
  TYPE (grid_t) :: grid
  INTEGER :: kgroup, nvert, ng1, ng2, ng3, nglen
  DOUBLE PRECISION :: t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t1prec, t2prec, t3prec, t4prec, t5prec, t6prec
  DOUBLE PRECISION :: t7prec, t8prec, t9prec, t10prec, tgathprec, tgradprec, tscalprec, tscatprec
  ! INTEGER, PARAMETER :: NB_TEST_MAX = 1, ITER_MAX = 1
  INTEGER, PARAMETER :: NB_TEST_MAX = 1, ITER_MAX = 25
  CHARACTER (len = 32) :: arg
  INTEGER :: nb_test, uniti, nb_iter, argc, i, debug_mode = 0
  CHARACTER (len = 256) :: type_test
  DOUBLE PRECISION :: gather_timer, grad_timer, scale_timer, scatter_timer
  INTEGER :: size_gather1, size_grad1, size_scale1, size_scatter1, iter_gather1, iter_grad1, iter_scale1, iter_scatter1
  INTEGER :: size_gather2, size_grad2, size_scale2, size_scatter2, iter_gather2, iter_grad2, iter_scale2, iter_scatter2
  INTEGER :: size_gather3, size_grad3, size_scale3, size_scatter3, iter_gather3, iter_grad3, iter_scale3, iter_scatter3
  INTEGER :: size_gather4, size_grad4, size_scale4, size_scatter4, iter_gather4, iter_grad4, iter_scale4, iter_scatter4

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
      t1    = zerod
      t2    = zerod
      t3    = zerod
      t4    = zerod
      t5    = zerod
      t6    = zerod
      t7    = zerod
      t8    = zerod
      t9    = zerod
      t10   = zerod

    DO nb_iter=1, ITER_MAX
      IF (nb_iter == 6) THEN
        t1    = zerod
        t2    = zerod
        t3    = zerod
        t4    = zerod
        t5    = zerod
        t6    = zerod
        t7    = zerod
        t8    = zerod
        t9    = zerod
        t10   = zerod
        tgath = zerod
        tgrad = zerod
        tscal = zerod
        tscat = zerod
      END IF


      CALL initialisation (grid)
      CALL nvtxEndRange

      IF (nb_iter == 1) THEN
        !$ACC ENTER DATA COPYIN(grid%ielno, grid%bnd%snc, grid%data_n%w, grid%data_n%grad_w, grid%data_n%w_spec, grid%data_n%grad_w_spec)
        !$ACC ENTER DATA COPYIN(grid%data_n%pressure, grid%data_n%grad_pressure, grid%data_n%temperature, grid%data_n%grad_temperature, grid%data_n%volninv)
      ELSE 
        ! Since the initialisation is made on the CPU, we need to update the GPU before each iter.
        !$ACC UPDATE DEVICE(grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
      END IF
      
      t1prec = t1
      t2prec = t2 
      t3prec = t3
      t4prec = t4
      t5prec = t5
      t6prec = t6
      t7prec = t7
      t8prec = t8
      t9prec = t9
      t10prec = t10
      tgathprec = tgath
      tgradprec = tgrad
      tscalprec = tscal
      tscatprec = tscat

      IF (debug_mode > 0 .AND. nb_iter == 1) THEN
        CALL check_grid (grid, debug_mode)
        CALL check_file_for_after(debug_mode)
      END IF

      size_gather1  = (grid%neq * 1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%neq * 1 * grid%nnode) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2
      size_grad1    = (grid%neq * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%ndim * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%neq * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)))
      size_scale1   = (grid%neq * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      size_scatter1 = (grid%neq * grid%ndim * grid%nnode) * 2 + (grid%neq * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2

      iter_gather1  = (grid%neq * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 2.5
      iter_grad1    = (grid%neq * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 4 + (grid%neq * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 3
      iter_scale1   = (grid%neq * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      iter_scatter1 = (grid%neq * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 3.5
      
      gather_timer  = zerod
      grad_timer    = zerod
      scale_timer   = zerod
      scatter_timer = zerod

      WRITE (*, *) "NGRAD 1"
      t1 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      grid%ngroup = 1
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, grid%neq, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w, grid%data_n%grad_w, gather_timer, grad_timer, scale_timer, scatter_timer)
      END DO

      CALL nvtxEndRange
      t2 = MPI_WTIME
      t2 = t2 + t2prec - t1prec

      IF (nb_iter == ITER_MAX) THEN
        PRINT *, "======== NGRAD 1 - Bandwidth Report (GBytes/s) ========"
        PRINT *, ">> Based on array size:"
        PRINT '(A,F10.3)', "  gather  : ", size_gather1  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", size_grad1    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", size_scale1   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", size_scatter1 / 1.0d9 / scatter_timer * 8
        PRINT *, ""
        PRINT *, ">> Based on number of iterations:"
        PRINT '(A,F10.3)', "  gather  : ", iter_gather1  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", iter_grad1    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", iter_scale1   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", iter_scatter1 / 1.0d9 / scatter_timer * 8
        PRINT *, "========================================================"
        PRINT *, ""
      END IF

      size_gather2  = (grid%neqs * 1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%neqs * 1 * grid%nnode) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2
      size_grad2    = (grid%neqs * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%ndim * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%neqs * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)))
      size_scale2   = (grid%neqs * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      size_scatter2 = (grid%neqs * grid%ndim * grid%nnode) * 2 + (grid%neqs * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2

      iter_gather2  = (grid%neqs * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 2.5
      iter_grad2    = (grid%neqs * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 4 + (grid%neqs * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 3
      iter_scale2   = (grid%neqs * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      iter_scatter2 = (grid%neqs * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 3.5
      
      gather_timer  = zerod
      grad_timer    = zerod
      scale_timer   = zerod
      scatter_timer = zerod

      WRITE (*, *) "NGRAD 2"
      t3 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, grid%neqs, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w_spec, grid%data_n%grad_w_spec, gather_timer, grad_timer, scale_timer, scatter_timer)
      END DO

      IF (nb_iter == ITER_MAX) THEN
        PRINT *, "======== NGRAD 2 - Bandwidth Report (GBytes/s) ========"
        PRINT *, ">> Based on array size:"
        PRINT '(A,F10.3)', "  gather  : ", size_gather2  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", size_grad2    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", size_scale2   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", size_scatter2 / 1.0d9 / scatter_timer * 8
        PRINT *, ""
        PRINT *, ">> Based on number of iterations:"
        PRINT '(A,F10.3)', "  gather  : ", iter_gather2  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", iter_grad2    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", iter_scale2   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", iter_scatter2 / 1.0d9 / scatter_timer * 8
        PRINT *, "========================================================"
        PRINT *, ""
      END IF

      CALL nvtxEndRange
      t4 = MPI_WTIME
      t4 = t4 + t4prec - t3prec

      size_gather3  = (1 * 1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (1 * 1 * grid%nnode) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2
      size_grad3    = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%ndim * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (1 * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)))
      size_scale3   = (1 * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      size_scatter3 = (1 * grid%ndim * grid%nnode) * 2 + (1 * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2

      iter_gather3  = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 2.5
      iter_grad3    = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 4 + (1 * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 3
      iter_scale3   = (1 * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      iter_scatter3 = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 3.5

      gather_timer  = zerod
      grad_timer    = zerod
      scale_timer   = zerod
      scatter_timer = zerod

      
      WRITE (*, *) "NGRAD 3"
      t5 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%pressure, grid%data_n%grad_pressure, gather_timer, grad_timer, scale_timer, scatter_timer)
      END DO
      
      CALL nvtxEndRange
      t6 = MPI_WTIME
      t6 = t6 + t6prec - t5prec

      IF (nb_iter == ITER_MAX) THEN
        PRINT *, "======== NGRAD 3 - Bandwidth Report (GBytes/s) ========"
        PRINT *, ">> Based on array size:"
        PRINT '(A,F10.3)', "  gather  : ", size_gather3  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", size_grad3    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", size_scale3   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", size_scatter3 / 1.0d9 / scatter_timer * 8
        PRINT *, ""
        PRINT *, ">> Based on number of iterations:"
        PRINT '(A,F10.3)', "  gather  : ", iter_gather3  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", iter_grad3    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", iter_scale3   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", iter_scatter3 / 1.0d9 / scatter_timer * 8
        PRINT *, "========================================================"
        PRINT *, ""
      END IF

      size_gather4  = (1 * 1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (1 * 1 * grid%nnode) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2
      size_grad4    = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (grid%ndim * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (1 * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)))
      size_scale4   = (1 * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      size_scatter4 = (1 * grid%ndim * grid%nnode) * 2 + (1 * grid%ndim * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) + (nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) / 2

      iter_gather4  = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 2.5
      iter_grad4    = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 4 + (1 * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3))) * 3
      iter_scale4   = (1 * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 2
      iter_scatter4 = (1 * nvert * (grid%nglength(1) + grid%nglength(2) + grid%nglength(3)) * grid%ndim) * 3.5
      
      gather_timer  = zerod
      grad_timer    = zerod
      scale_timer   = zerod
      scatter_timer = zerod

      
      WRITE (*, *) "NGRAD 4"
      t7 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%temperature, grid%data_n%grad_temperature, gather_timer, grad_timer, scale_timer, scatter_timer)
      END DO
      
      CALL nvtxEndRange
      t8 = MPI_WTIME
      t8 = t8 + t8prec - t7prec

      IF (nb_iter == ITER_MAX) THEN
        PRINT *, "======== NGRAD 4 - Bandwidth Report (GBytes/s) ========"
        PRINT *, ">> Based on array size:"
        PRINT '(A,F10.3)', "  gather  : ", size_gather4  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", size_grad4    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", size_scale4   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", size_scatter4 / 1.0d9 / scatter_timer * 8
        PRINT *, ""
        PRINT *, ">> Based on number of iterations:"
        PRINT '(A,F10.3)', "  gather  : ", iter_gather4  / 1.0d9 / gather_timer  * 8
        PRINT '(A,F10.3)', "  grad    : ", iter_grad4    / 1.0d9 / grad_timer    * 8
        PRINT '(A,F10.3)', "  scale   : ", iter_scale4   / 1.0d9 / scale_timer   * 8
        PRINT '(A,F10.3)', "  scatter : ", iter_scatter4 / 1.0d9 / scatter_timer * 8
        PRINT *, "========================================================"
        PRINT *, ""


        PRINT *, "  iter scatter4 : ", iter_grad4
        PRINT *, "  size scatter4 : ", size_grad4

      END IF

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
      t10 = t10 + t10prec - t9prec 
    

      IF (DEBUG_MODE > 0) THEN
        !$ACC UPDATE SELF (grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
        CALL check_grid_after_cons_tens (grid, debug_mode)
      END IF

      ! IF (MODULO(10 * (nb_iter - 1), ITER_MAX) == 0) THEN
      !   WRITE (6, *) "    "
      !   WRITE (6, *) "============================================================="
      !   WRITE (6, *) "    "
      !   WRITE (6, *) "Iter: ", nb_iter 

      !   WRITE (6, *) "Time ngrad", t8-t7 + t6-t5 + t4-t3 + t2-t1 - t8prec + t7prec - t6prec + t5prec - t4prec + t3prec - t2prec + t1prec
      !   WRITE (6, '(1A21, 1D)') "   for w.          : ", t2-t1 - t2prec + t1prec
      !   WRITE (6, '(1A21, 1D)') "   for w_spec.     : ", t4-t3 - t4prec + t3prec
      !   WRITE (6, '(1A21, 1D)') "   for pressure    : ", t6-t5 - t6prec + t5prec
      !   WRITE (6, '(1A21, 1D)') "   for temperature : ", t8-t7 - t8prec + t7prec
      !   WRITE (6, '(1A21, 1D)') "Total time gather  : ", tgath - tgathprec
      !   WRITE (6, '(1A21, 1D)') "Total time grad    : ", tgrad - tgradprec
      !   WRITE (6, '(1A21, 1D)') "Total time scale   : ", tscal - tscalprec
      !   WRITE (6, '(1A21, 1D)') "Total time scatter : ", tscat - tscatprec
      !   WRITE (6, *) "Time cons_tens", t10-t9 - t10prec + t9prec
      !   WRITE (6, *) "Total time", t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1 - t10prec + t9prec - t8prec + t7prec - t6prec + t5prec - t4prec + t3prec - t2prec + t1prec
      !   WRITE (6, *) "    "
      !   WRITE (6, *) "============================================================="
      !   WRITE (6, *) "    "
      ! END IF

    END DO
    
    ! WRITE (6, *) "    "
    ! WRITE (6, *) "    "
    ! WRITE (6, *) "============================================================="
    ! WRITE (6, *) "============================================================="
    ! WRITE (6, *) "    "
    ! WRITE (6, *) "    "
    ! WRITE (6, *) "ITER MAX - 5 : ", ITER_MAX - 5

    ! WRITE (6, *) "Time ngrad", (t8-t7 + t6-t5 + t4-t3 + t2-t1) / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "   for w.          : ", (t2-t1) / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "   for w_spec.     : ", (t4-t3) / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "   for pressure    : ", (t6-t5) / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "   for temperature : ", (t8-t7) / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "Total time gather  : ", tgath / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "Total time grad    : ", tgrad / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "Total time scale   : ", tscal / (ITER_MAX - 5)
    ! WRITE (6, '(1A21, 1D)') "Total time scatter : ", tscat / (ITER_MAX - 5)
    ! WRITE (6, *) "Time cons_tens", (t10-t9) / (ITER_MAX - 5)
    ! WRITE (6, *) "Total time", (t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1) / (ITER_MAX - 5)
    ! WRITE (6, *) "    "
    ! WRITE (6, *) "    "
    ! WRITE (6, *) "============================================================="
    ! WRITE (6, *) "============================================================="
    ! WRITE (6, *) "    "
    ! WRITE (6, *) "    "

    type_test="default"
    CALL save_values (type_test, 7, nb_test, t2-t1, t4-t3, t6-t5, t8-t7, tgath, tgrad, tscal, tscat, t10-t9)
    CALL finalisation (grid)
  END DO

END PROGRAM test
