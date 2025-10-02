PROGRAM test
 
  USE mod_param_defs
  USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat
  USE mod_readers, ONLY: check_grid, check_file_for_after, check_grid_after_ngrad, check_grid_after_cons_tens
  USE mod_grid, ONLY: grid_t, pr
  USE mod_ngrad, ONLY: ngrad
  USE mod_save_values
  USE mod_dump
  USE MPI, ONLY : MPI_WTIME
  USE NVTX
 
  IMPLICIT NONE
 
  TYPE (grid_t) :: grid
  INTEGER :: kgroup, nvert, ng1, ng2, ng3, nglen
  DOUBLE PRECISION :: t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t1prec, t2prec, t3prec, t4prec, t5prec, t6prec
  DOUBLE PRECISION :: t7prec, t8prec, t9prec, t10prec, tgathprec, tgradprec, tscalprec, tscatprec
  DOUBLE PRECISION :: t_ngrad1, t_ngrad2, t_ngrad3, t_ngrad4, tcons_tens, tfullngrad
  DOUBLE PRECISION :: t_gather1(1:48), t_gather2(1:48), t_gather3(1:48), t_gather4(1:48)
  DOUBLE PRECISION :: t_grad1(1:48), t_grad2(1:48), t_grad3(1:48), t_grad4(1:48)
  DOUBLE PRECISION :: t_scale1(1:48), t_scale2(1:48), t_scale3(1:48), t_scale4(1:48)
  DOUBLE PRECISION :: t_scatter1(1:48), t_scatter2(1:48), t_scatter3(1:48), t_scatter4(1:48)
  INTEGER, PARAMETER :: NB_TEST_MAX = 1, ITER_MAX = 25
  CHARACTER(len = 32) :: arg
  INTEGER :: nb_test, uniti, nb_iter, argc, i, debug_mode = 0
  CHARACTER (len = 256) :: type_test
  ! Saving/Reading/Checking gradient results.
  INTEGER :: dims3D(3)
  INTEGER :: dims2D(2)
  REAL(pr), ALLOCATABLE :: tmp1(:,:,:)
  REAL(pr), ALLOCATABLE :: tmp2(:,:,:)
  ! Parameters.
  LOGICAL, PARAMETER :: SAVE_GRADIENT_RESULTS = .FALSE.
  LOGICAL, PARAMETER :: BENCHMARK_FIRST_3_COLORS = .FALSE.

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

    t_ngrad1 = zerod
    t_ngrad2 = zerod
    t_ngrad3 = zerod
    t_ngrad4 = zerod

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

        tfullngrad = zerod
        tcons_tens = zerod

        t_ngrad1 = zerod
        t_ngrad2 = zerod
        t_ngrad3 = zerod
        t_ngrad4 = zerod

        t_gather1(:) = zerod
        t_gather2(:) = zerod
        t_gather3(:) = zerod
        t_gather4(:) = zerod

        t_grad1(:) = zerod
        t_grad2(:) = zerod
        t_grad3(:) = zerod
        t_grad4(:) = zerod

        t_scale1(:) = zerod
        t_scale2(:) = zerod
        t_scale3(:) = zerod
        t_scale4(:) = zerod

        t_scatter1(:) = zerod
        t_scatter2(:) = zerod
        t_scatter3(:) = zerod
        t_scatter4(:) = zerod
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

      IF (debug_mode > 0 .AND. nb_iter == 1) THEN
        CALL check_grid (grid, debug_mode)
        CALL check_file_for_after(debug_mode)
      END IF
      
      IF (BENCHMARK_FIRST_3_COLORS == .TRUE.) THEN
        grid%ngbegin(2, 1) = 1
        grid%ngbegin(3, 1) = 1
        grid%nglength(1)   = 118367

        grid%ngbegin(2, 2) = 473469
        grid%ngbegin(3, 2) = 1420405
        grid%nglength(2)   = 117652

        grid%ngbegin(2, 3) = 944077
        grid%ngbegin(3, 3) = 2832229
        grid%nglength(3)   = 116914
      END IF

      WRITE (*, *) "NGRAD1"
      t1 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, grid%neq, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w, grid%data_n%grad_w, kgroup, t_gather1, t_grad1, t_scale1, t_scatter1)
      END DO

      CALL nvtxEndRange
      t2 = MPI_WTIME
      t_ngrad1 = t_ngrad1 + (t2-t1)

      WRITE (*, *) "NGRAD2"
      t3 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, grid%neqs, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w_spec, grid%data_n%grad_w_spec, kgroup, t_gather2, t_grad2, t_scale2, t_scatter2)
      END DO

      CALL nvtxEndRange
      t4 = MPI_WTIME
      t_ngrad2 = t_ngrad2 + (t4-t3)

      WRITE (*, *) "NGRAD3"
      t5 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")

      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%pressure, grid%data_n%grad_pressure, kgroup, t_gather3, t_grad3, t_scale3, t_scatter3)
      END DO
      
      CALL nvtxEndRange
      t6 = MPI_WTIME
      t_ngrad3 = t_ngrad3 + (t6-t5)
      
      WRITE (*, *) "NGRAD4"
      t7 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%temperature, grid%data_n%grad_temperature, kgroup, t_gather4, t_grad4, t_scale4, t_scatter4)
      END DO
      
      CALL nvtxEndRange
      t8 = MPI_WTIME
      t_ngrad4 = t_ngrad4 + (t8-t7)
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
    
    ! Compute time average.
    tgath = tgath / (ITER_MAX - 5)
    tgrad = tgrad / (ITER_MAX - 5)
    tscal = tscal / (ITER_MAX - 5)
    tscat = tscat / (ITER_MAX - 5)

    tfullngrad = tfullngrad / (ITER_MAX - 5)
    tcons_tens = tcons_tens / (ITER_MAX - 5)

    t_ngrad1 = t_ngrad1 / (ITER_MAX - 5)
    t_ngrad2 = t_ngrad2 / (ITER_MAX - 5)
    t_ngrad3 = t_ngrad3 / (ITER_MAX - 5)
    t_ngrad4 = t_ngrad4 / (ITER_MAX - 5)

    t_gather1(:) = t_gather1(:) / (ITER_MAX - 5)
    t_gather2(:) = t_gather2(:) / (ITER_MAX - 5)
    t_gather3(:) = t_gather3(:) / (ITER_MAX - 5)
    t_gather4(:) = t_gather4(:) / (ITER_MAX - 5)

    t_grad1(:) = t_grad1(:) / (ITER_MAX - 5)
    t_grad2(:) = t_grad2(:) / (ITER_MAX - 5)
    t_grad3(:) = t_grad3(:) / (ITER_MAX - 5)
    t_grad4(:) = t_grad4(:) / (ITER_MAX - 5)

    t_scale1(:) = t_scale1(:) / (ITER_MAX - 5)
    t_scale2(:) = t_scale2(:) / (ITER_MAX - 5)
    t_scale3(:) = t_scale3(:) / (ITER_MAX - 5)
    t_scale4(:) = t_scale4(:) / (ITER_MAX - 5)

    t_scatter1(:) = t_scatter1(:) / (ITER_MAX - 5)
    t_scatter2(:) = t_scatter2(:) / (ITER_MAX - 5)
    t_scatter3(:) = t_scatter3(:) / (ITER_MAX - 5)
    t_scatter4(:) = t_scatter4(:) / (ITER_MAX - 5)


    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "ITER MAX - 5 : ", ITER_MAX - 5

    WRITE(6, *) "Time total  :", tfullngrad + tcons_tens
    WRITE(6, *) "    "
    WRITE(6, *) "Time full ngrad  :", tfullngrad
    WRITE(6, *) "Time cons_tens   :", tcons_tens
    WRITE(6, *) "    "
    WRITE(6, *) "Time ngrad1      :", t_ngrad1
    WRITE(6, *) "Time ngrad2      :", t_ngrad2
    WRITE(6, *) "Time ngrad3      :", t_ngrad3
    WRITE(6, *) "Time ngrad4      :", t_ngrad4
    WRITE(6, *) "    "
    WRITE(6, *) "Time gather      :", tgath
    WRITE(6, *) "Time grad        :", tgrad
    WRITE(6, *) "Time scale       :", tscal
    WRITE(6, *) "Time scatter     :", tscat

    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "

    ! Printing FLOP and MEMOP.
    WRITE (*, *) ""
    WRITE(*,'(A)') ">>> Printing the number of FLOP and MEMOP ..."
    WRITE (*, *) "-> 1SUM FLOP:", 6*(grid%ncell * grid%neq * grid%nvert_max) + 3*(grid%ncell * grid%neq) + (grid%ndim * grid%ncell * grid%neq) + 2*(grid%ndim * grid%neq * grid%ncell) + 0.5*(grid%ndim * grid%neq * grid%ncell)
    WRITE (*, *) "-> 1SUM MEM:", (grid%neq * grid%ndim * nvert * grid%ncell) * 2.5 + (grid%neq * nvert * grid%ncell) * 4 + (grid%neq * grid%ncell) * 3 + (grid%neq * grid%ncell * grid%ndim) * 2 + (grid%neq * nvert * grid%ncell * grid%ndim) * 3.5
    WRITE (*, *) "-> 2SUM FLOP:", 6*(grid%ncell * grid%neqs * grid%nvert_max) + 3*(grid%ncell * grid%neqs) + (grid%ndim * grid%ncell * grid%neqs) + 2*(grid%ndim * grid%neqs * grid%ncell) + 0.5*(grid%ndim * grid%neqs * grid%ncell)
    WRITE (*, *) "-> 2SUM MEM:", (grid%neqs * grid%ndim * nvert * grid%ncell) * 2.5 + (grid%neqs * nvert * grid%ncell) * 4 + (grid%neqs * grid%ncell) * 3 + (grid%neqs * grid%ncell * grid%ndim) * 2 + (grid%neqs * nvert * grid%ncell * grid%ndim) * 3.5
    WRITE (*, *) "-> 3SUM FLOP:", 6*(grid%ncell * 1 * grid%nvert_max) + 3*(grid%ncell * 1) + (grid%ndim * grid%ncell * 1) + 2*(grid%ndim * 1 * grid%ncell) + 0.5*(grid%ndim * 1 * grid%ncell)
    WRITE (*, *) "-> 3SUM MEM:", (1 * grid%ndim * nvert * grid%ncell) * 2.5 + (1 * nvert * grid%ncell) * 4 + (1 * grid%ncell) * 3 + (1 * grid%ncell * grid%ndim) * 2 + (1 * nvert * grid%ncell * grid%ndim) * 3.5
    WRITE (*, *) "-> 4SUM FLOP:", 6*(grid%ncell * 1 * grid%nvert_max) + 3*(grid%ncell * 1) + (grid%ndim * grid%ncell * 1) + 2*(grid%ndim * 1 * grid%ncell) + 0.5*(grid%ndim * 1 * grid%ncell)
    WRITE (*, *) "-> 4SUM MEM:", (1 * grid%ndim * nvert * grid%ncell) * 2.5 + (1 * nvert * grid%ncell) * 4 + (1 * grid%ncell) * 3 + (1 * grid%ncell * grid%ndim) * 2 + (1 * nvert * grid%ncell * grid%ndim) * 3.5
    WRITE (*, *) ""

    ! Checking gradient results.
    !$ACC UPDATE HOST (grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
    WRITE(*,'(A)') ">>> Checking gradient results ..."

    ! --- grad_w (3D)
    dims3D(1) = SIZE(grid%data_n%grad_w, 1)
    dims3D(2) = SIZE(grid%data_n%grad_w, 2)
    dims3D(3) = SIZE(grid%data_n%grad_w, 3)
    IF (SAVE_GRADIENT_RESULTS) CALL dump_real_array(3, dims3D, grid%data_n%grad_w, 'grad_w')
    CALL check_real_array(grid%data_n%grad_w, 'grad_w')

    ! --- grad_w_spec (3D)
    dims3D(1) = SIZE(grid%data_n%grad_w_spec, 1)
    dims3D(2) = SIZE(grid%data_n%grad_w_spec, 2)
    dims3D(3) = SIZE(grid%data_n%grad_w_spec, 3)
    IF (SAVE_GRADIENT_RESULTS) CALL dump_real_array(3, dims3D, grid%data_n%grad_w_spec, 'grad_w_spec')
    CALL check_real_array(grid%data_n%grad_w_spec, 'grad_w_spec')

    ! --- grad_pressure (2D)
    dims2D(1) = SIZE(grid%data_n%grad_pressure, 1)
    dims2D(2) = SIZE(grid%data_n%grad_pressure, 2)
    ALLOCATE(tmp1(dims2D(1), dims2D(2), 1))
    tmp1(:,:,1) = grid%data_n%grad_pressure
    IF (SAVE_GRADIENT_RESULTS) CALL dump_real_array(2, dims2D, tmp1, 'grad_pressure')
    CALL check_real_array(tmp1, 'grad_pressure')
    DEALLOCATE(tmp1)

    ! --- grad_temperature (2D)
    dims2D(1) = SIZE(grid%data_n%grad_temperature, 1)
    dims2D(2) = SIZE(grid%data_n%grad_temperature, 2)
    ALLOCATE(tmp2(dims2D(1), dims2D(2), 1))
    tmp2(:,:,1) = grid%data_n%grad_temperature
    IF (SAVE_GRADIENT_RESULTS) CALL dump_real_array(2, dims2D, tmp2, 'grad_temperature')
    CALL check_real_array(tmp2, 'grad_temperature')
    DEALLOCATE(tmp2)

    ! Saving benchmark color results.
    IF (BENCHMARK_FIRST_3_COLORS == .TRUE.) THEN
      ! Save results when BENCHMARK_FIRST_3_COLORS is true.

      WRITE(*, *) ">>> Saving benchmark color, groupped by color."
      CALL save_benchmark_color_groupped_by_routine_color("ngrad_color_1", 1, &
                                                          (t_gather1+t_grad1+t_scale1+t_scatter1), &
                                                          (t_gather2+t_grad2+t_scale2+t_scatter2), &
                                                          (t_gather3+t_grad3+t_scale3+t_scatter3), &
                                                          (t_gather4+t_grad4+t_scale4+t_scatter4))
      CALL save_benchmark_color_groupped_by_routine_color("ngrad_color_2", 2, &
                                                          (t_gather1+t_grad1+t_scale1+t_scatter1), &
                                                          (t_gather2+t_grad2+t_scale2+t_scatter2), &
                                                          (t_gather3+t_grad3+t_scale3+t_scatter3), &
                                                          (t_gather4+t_grad4+t_scale4+t_scatter4))
      CALL save_benchmark_color_groupped_by_routine_color("ngrad_color_3", 3, &
                                                          (t_gather1+t_grad1+t_scale1+t_scatter1), &
                                                          (t_gather2+t_grad2+t_scale2+t_scatter2), &
                                                          (t_gather3+t_grad3+t_scale3+t_scatter3), &
                                                          (t_gather4+t_grad4+t_scale4+t_scatter4))

      WRITE(*, *) ">>> Saving benchmark color, groupped by routine and color."

      CALL save_benchmark_color_groupped_by_routine_color("gather_color_1", 1, t_gather1, t_gather2, t_gather3, t_gather4)
      CALL save_benchmark_color_groupped_by_routine_color("grad_color_1", 1, t_grad1, t_grad2, t_grad3, t_grad4)
      CALL save_benchmark_color_groupped_by_routine_color("scale_color_1", 1, t_scale1, t_scale2, t_scale3, t_scale4)
      CALL save_benchmark_color_groupped_by_routine_color("scatter_color_1", 1, t_scatter1, t_scatter2, t_scatter3, t_scatter4)

      CALL save_benchmark_color_groupped_by_routine_color("gather_color_2", 2, t_gather1, t_gather2, t_gather3, t_gather4)
      CALL save_benchmark_color_groupped_by_routine_color("grad_color_2", 2, t_grad1, t_grad2, t_grad3, t_grad4)
      CALL save_benchmark_color_groupped_by_routine_color("scale_color_2", 2, t_scale1, t_scale2, t_scale3, t_scale4)
      CALL save_benchmark_color_groupped_by_routine_color("scatter_color_2", 2, t_scatter1, t_scatter2, t_scatter3, t_scatter4)

      CALL save_benchmark_color_groupped_by_routine_color("gather_color_3", 3, t_gather1, t_gather2, t_gather3, t_gather4)
      CALL save_benchmark_color_groupped_by_routine_color("grad_color_3", 3, t_grad1, t_grad2, t_grad3, t_grad4)
      CALL save_benchmark_color_groupped_by_routine_color("scale_color_3", 3, t_scale1, t_scale2, t_scale3, t_scale4)
      CALL save_benchmark_color_groupped_by_routine_color("scatter_color_3", 3, t_scatter1, t_scatter2, t_scatter3, t_scatter4)
    
    ELSE
      ! Save results when BENCHMARK_FIRST_3_COLORS is false.
      WRITE(*, *) ">>> Saving benchmark color, groupped by routine."

      CALL save_benchmark_color_groupped_by_routine("routine_gather_ngrad1", t_gather1)
      CALL save_benchmark_color_groupped_by_routine("routine_gather_ngrad2", t_gather2)
      CALL save_benchmark_color_groupped_by_routine("routine_gather_ngrad3", t_gather3)
      CALL save_benchmark_color_groupped_by_routine("routine_gather_ngrad4", t_gather4)

      CALL save_benchmark_color_groupped_by_routine("routine_grad_ngrad1", t_grad1)
      CALL save_benchmark_color_groupped_by_routine("routine_grad_ngrad2", t_grad2)
      CALL save_benchmark_color_groupped_by_routine("routine_grad_ngrad3", t_grad3)
      CALL save_benchmark_color_groupped_by_routine("routine_grad_ngrad4", t_grad4)

      CALL save_benchmark_color_groupped_by_routine("routine_scale_ngrad1", t_scale1)
      CALL save_benchmark_color_groupped_by_routine("routine_scale_ngrad2", t_scale2)
      CALL save_benchmark_color_groupped_by_routine("routine_scale_ngrad3", t_scale3)
      CALL save_benchmark_color_groupped_by_routine("routine_scale_ngrad4", t_scale4)

      CALL save_benchmark_color_groupped_by_routine("routine_scatter_ngrad1", t_scatter1)
      CALL save_benchmark_color_groupped_by_routine("routine_scatter_ngrad2", t_scatter2)
      CALL save_benchmark_color_groupped_by_routine("routine_scatter_ngrad3", t_scatter3)
      CALL save_benchmark_color_groupped_by_routine("routine_scatter_ngrad4", t_scatter4)

      WRITE(*, *) ">>> Saving benchmark color, ngrad."
      CALL save_benchmark_color_groupped_by_routine("routine_ngrad1", t_gather1 + t_grad1 + t_scale1 + t_scatter1)
      CALL save_benchmark_color_groupped_by_routine("routine_ngrad2", t_gather2 + t_grad2 + t_scale2 + t_scatter2)
      CALL save_benchmark_color_groupped_by_routine("routine_ngrad3", t_gather3 + t_grad3 + t_scale3 + t_scatter3)
      CALL save_benchmark_color_groupped_by_routine("routine_ngrad4", t_gather4 + t_grad4 + t_scale4 + t_scatter4)
    END IF

    CALL finalisation (grid)
  END DO

END PROGRAM test
