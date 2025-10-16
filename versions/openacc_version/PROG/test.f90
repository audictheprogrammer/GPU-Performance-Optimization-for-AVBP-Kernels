PROGRAM test
 
  USE mod_param_defs
  USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat
  USE mod_readers, ONLY: check_grid, check_file_for_after, check_grid_after_ngrad, check_grid_after_cons_tens
  USE mod_grid, ONLY: grid_t, pr
  USE mod_ngrad, ONLY: ngrad
  USE mod_save_values
  USE MPI, ONLY : MPI_WTIME
  USE NVTX
  USE mod_dump
  USE mod_coloring

  IMPLICIT NONE
 
  TYPE (grid_t) :: grid
  INTEGER :: nvert, ng1, ng2, ng3, nglen
  DOUBLE PRECISION :: t1, t2, t3, t4, t5, t6, t7, t8, t9, t10
  DOUBLE PRECISION :: t_ngrad1, t_ngrad2, t_ngrad3, t_ngrad4, t_cons_tens
  DOUBLE PRECISION :: t_gather1(1:48), t_gather2(1:48), t_gather3(1:48), t_gather4(1:48)
  DOUBLE PRECISION :: t_grad1(1:48), t_grad2(1:48), t_grad3(1:48), t_grad4(1:48)
  DOUBLE PRECISION :: t_scale1(1:48), t_scale2(1:48), t_scale3(1:48), t_scale4(1:48)
  DOUBLE PRECISION :: t_scatter1(1:48), t_scatter2(1:48), t_scatter3(1:48), t_scatter4(1:48)
  INTEGER, PARAMETER :: NB_WARMUP_ITER = 5, ITER_MAX = 25
  CHARACTER (len = 32) :: arg
  INTEGER :: nb_test, uniti, nb_iter, i, debug_mode = 0
  CHARACTER (len = 256) :: type_test
  ! Saving/Reading/Checking gradient results.
  INTEGER :: dims3D(3)
  INTEGER :: dims2D(2)
  REAL(pr), ALLOCATABLE :: tmp1(:,:,:)
  REAL(pr), ALLOCATABLE :: tmp2(:,:,:)
  LOGICAL, PARAMETER :: SAVE_GRADIENT_RESULTS = .FALSE.
  ! For cell-coloring variables.
  INTEGER(KIND=4), ALLOCATABLE :: cell_neighbors(:), cell_color(:), colored_cells(:), cell_neighbors_offset(:), colored_cells_offset(:)
  INTEGER, ALLOCATABLE :: dims_read(:)
  INTEGER :: ndim, nb_color, nb_cell, k
  LOGICAL, PARAMETER :: COMPUTE_CELLCELLS = .FALSE.
  LOGICAL, PARAMETER :: COMPUTE_COLORING = .FALSE.
  REAL :: mean
  ! Benchmark first three colors mode.
  LOGICAL, PARAMETER :: BENCHMARK_FIRST_3_COLORS = .TRUE.

  WRITE(*, *) "========== Program started =========="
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

  CALL initialisation_test(1)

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

  tgath = zerod
  tgrad = zerod
  tscal = zerod
  tscat = zerod

  t_ngrad1 = zerod
  t_ngrad2 = zerod
  t_ngrad3 = zerod
  t_ngrad4 = zerod
  
  t_cons_tens = zerod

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

  CALL initialisation (grid)

  IF (debug_mode > 0) THEN
    CALL check_grid (grid, debug_mode)
    CALL check_file_for_after(debug_mode)
  END IF

  t1 = MPI_WTIME()
  ! Compute or read the cell_neighbors array.
  WRITE(*, '(A)') ">>> Getting cell_neighbors"
  IF (COMPUTE_CELLCELLS == .TRUE.) THEN
    CALL nvtxStartRange("Computation of cell_neighbors")
    CALL compute_cell_neighbors(grid, cell_neighbors, cell_neighbors_offset, nb_cell)
    CALL nvtxEndRange
  ELSE
    CALL read_int_array(cell_neighbors, dims_read, ndim, "cell_neighbors_reverse")
    CALL read_int_array(cell_neighbors_offset, dims_read, ndim, "cell_neighbors_offset_reverse")
  END IF

  t2 = MPI_WTIME()
  WRITE(*, *) "-> cell_neighbors size : ", SIZE(cell_neighbors)
  WRITE(*, *) "-> cell_neighbors_offset size : ", SIZE(cell_neighbors_offset)

  WRITE(*, '(A,F10.4,A)') "<<< [compute_cell_neighbors] (elapsed: ", t2 - t1, " s)"
  WRITE(*, *)

  t1 = MPI_WTIME()

  ! Getting cell_color + colored_cells + colored_cells_offset.
  WRITE(*, '(A)') ">>> Getting colored cells"
  IF (COMPUTE_COLORING == .TRUE.) THEN
    ALLOCATE(cell_color(grid%ncell))
    CALL nvtxStartRange("Computation of coloring")
    CALL coloring(grid, cell_neighbors, cell_neighbors_offset, nb_cell, nb_color, cell_color, colored_cells, colored_cells_offset)
    CALL nvtxEndRange
  ELSE
    CALL read_int_array(cell_color, dims_read, ndim, "cell_color_reverse")
    CALL read_int_array(colored_cells, dims_read, ndim, "colored_cells_reverse")
    CALL read_int_array(colored_cells_offset, dims_read, ndim, "colored_cells_offset_reverse")
    nb_color = SIZE(colored_cells_offset) - 1
  END IF

  t2 = MPI_WTIME()

  WRITE(*, '(A,F10.4,A)') "<<< [coloring] (elapsed: ", t2 - t1, " s)"
  WRITE(*, *)

  ! Compute some statistics about colored cells.
  WRITE(*, '(">>> Statistics about colored cells.")')
  
  mean = 0
  DO i = 1, nb_color
    mean = mean + colored_cells_offset(i+1) - colored_cells_offset(i)
    WRITE(*, '(" -> Color ", I2, ": ", I8)') i,  colored_cells_offset(i+1) - colored_cells_offset(i)
  END DO
  mean = mean / nb_color

  WRITE(*, '(" -> Number of colors:", I0)') nb_color
  WRITE(*, '(" -> Average number of colored cells per color: ", F10.3)') mean

  WRITE(*, '("<<< [Statistics of colored cells]")')
  WRITE(*, *)

  WRITE(*, '(A)') ">>> Permuting ielno."
  t1 = MPI_WTIME()
  CALL color_permutation_int(cell_color, colored_cells, colored_cells_offset, grid%ielno, grid%nvert_max) ! step = nvert
  t2 = MPI_WTIME()
  WRITE(*, '(A,F10.4,A)') "<<< [color_permutation_int] (elapsed: ", t2 - t1, " s)"
  WRITE(*, *)

  WRITE(*, '(A)') ">>> Permuting snc."
  t1 = MPI_WTIME()
  CALL color_permutation_real(cell_color, colored_cells, colored_cells_offset, grid%bnd%snc, grid%nvert_max * grid%ndim) ! step = nvert * ndim
  t2 = MPI_WTIME()
  WRITE(*, '(A,F10.4,A)') "<<< [color_permutation_real] (elapsed: ", t2 - t1, " s)"
  WRITE(*, *)

  ! Adapting grid's parameters to loop over group of colors.
  DEALLOCATE(grid%ngbegin)
  DEALLOCATE(grid%nglength)
  ALLOCATE(grid%ngbegin(3, nb_color))
  ALLOCATE(grid%nglength(nb_color))

  nvert = grid%nvert_max
  ndim = grid%ndim

  grid%ngbegin(2, 1) = 1
  grid%ngbegin(3, 1) = 1
  grid%nglength(1) = colored_cells_offset(2) - colored_cells_offset(1)

  DO k = 2, nb_color
    grid%ngbegin(2, k) = grid%ngbegin(2, k-1) + grid%nglength(k-1) * nvert
    grid%ngbegin(3, k) = grid%ngbegin(3, k-1) + grid%nglength(k-1) * nvert * ndim
    grid%nglength(k) = colored_cells_offset(k+1) - colored_cells_offset(k)
  END DO


  IF (BENCHMARK_FIRST_3_COLORS == .TRUE.) THEN
    nb_color = 3
  END IF

  DEALLOCATE(cell_neighbors, cell_neighbors_offset)
  DEALLOCATE(cell_color, colored_cells, colored_cells_offset)

  !$ACC ENTER DATA COPYIN(grid%ielno, grid%bnd%snc, grid%data_n%w, grid%data_n%grad_w, grid%data_n%w_spec, grid%data_n%grad_w_spec)
  !$ACC ENTER DATA COPYIN(grid%data_n%pressure, grid%data_n%grad_pressure, grid%data_n%temperature, grid%data_n%grad_temperature, grid%data_n%volninv)

  DO nb_iter=1, ITER_MAX
    WRITE(*, '(A,I4,A,I4)') ">>> Iteration: ", nb_iter, " out of ", ITER_MAX
    IF (nb_iter == NB_WARMUP_ITER+1) THEN
      ! Warmup iterations.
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

    grid%data_n%grad_w = 0
    grid%data_n%grad_w_spec = 0
    grid%data_n%grad_pressure = 0
    grid%data_n%grad_temperature = 0
    !$ACC UPDATE DEVICE(grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)

    WRITE(*, *) "-> NGRAD 1"
    t1 = MPI_WTIME()
    CALL nvtxStartRange("Computation of ngrad_1")
    DO k=1, nb_color
      ng2   = grid%ngbegin(2, k)
      ng3   = grid%ngbegin(3, k)
      nglen = grid%nglength(k)
      CALL ngrad (grid, grid%neq, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w, grid%data_n%grad_w, k, t_gather1, t_grad1, t_scale1, t_scatter1)
    END DO
    
    CALL nvtxEndRange
    t2 = MPI_WTIME()
    t_ngrad1 = t_ngrad1 + (t2-t1)

    WRITE(*, *) "-> NGRAD 2"
    t3 = MPI_WTIME()
    CALL nvtxStartRange("Computation of ngrad_2")
    DO k=1, nb_color
      ng2   = grid%ngbegin(2, k)
      ng3   = grid%ngbegin(3, k)
      nglen = grid%nglength(k)
      CALL ngrad (grid, grid%neqs, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w_spec, grid%data_n%grad_w_spec, k, t_gather2, t_grad2, t_scale2, t_scatter2)
    END DO

    CALL nvtxEndRange
    t4 = MPI_WTIME()
    t_ngrad2 = t_ngrad2 + (t4-t3)
    
    WRITE(*, *) "-> NGRAD 3"
    t5 = MPI_WTIME()
    CALL nvtxStartRange("Computation of ngrad_3")
    DO k=1, nb_color
      ng2   = grid%ngbegin(2, k)
      ng3   = grid%ngbegin(3, k)
      nglen = grid%nglength(k)
      CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%pressure, grid%data_n%grad_pressure, k, t_gather3, t_grad3, t_scale3, t_scatter3)
    END DO

    CALL nvtxEndRange
    t6 = MPI_WTIME()
    t_ngrad3 = t_ngrad3 + (t6-t5)
    
    WRITE(*, *) "-> NGRAD 4"
    t7 = MPI_WTIME()
    CALL nvtxStartRange("Computation of ngrad_4")
    DO k=1, nb_color
      ng2   = grid%ngbegin(2, k)
      ng3   = grid%ngbegin(3, k)
      nglen = grid%nglength(k)
      CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%temperature, grid%data_n%grad_temperature, k, t_gather4, t_grad4, t_scale4, t_scatter4)
    END DO
    
    CALL nvtxEndRange
    t8 = MPI_WTIME()
    t_ngrad4 = t_ngrad4 + (t8-t7)

    IF (DEBUG_MODE > 0) THEN
      !$ACC UPDATE SELF (grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
      CALL check_grid_after_ngrad (grid, debug_mode)
    END IF

    t9 = MPI_WTIME()
    CALL nvtxStartRange("Computation of cons_tens")

    CALL cons_tens (grid%nnode, grid%neq, grid%ndim, grid%data_n%volninv, grid%data_n%grad_w, grid%data_n%grad_w)
    CALL cons_tens (grid%nnode, 1, grid%ndim, grid%data_n%volninv, grid%data_n%grad_pressure, grid%data_n%grad_pressure)
    CALL cons_tens (grid%nnode, 1, grid%ndim, grid%data_n%volninv, grid%data_n%grad_temperature, grid%data_n%grad_temperature)
    CALL cons_tens (grid%nnode, grid%neqs, grid%ndim, grid%data_n%volninv, grid%data_n%grad_w_spec, grid%data_n%grad_w_spec)

    CALL nvtxEndRange
    t10 = MPI_WTIME()
    t_cons_tens = t_cons_tens + (t10-t9)
  

    IF (DEBUG_MODE > 0) THEN
      !$ACC UPDATE SELF (grid%data_n%grad_w, grid%data_n%grad_w_spec, grid%data_n%grad_pressure, grid%data_n%grad_temperature)
      CALL check_grid_after_cons_tens (grid, debug_mode)
    END IF

  END DO

  ! Compute time average.
  tgath = tgath / (ITER_MAX - NB_WARMUP_ITER)
  tgrad = tgrad / (ITER_MAX - NB_WARMUP_ITER)
  tscal = tscal / (ITER_MAX - NB_WARMUP_ITER)
  tscat = tscat / (ITER_MAX - NB_WARMUP_ITER)

  t_ngrad1 = t_ngrad1 / (ITER_MAX - NB_WARMUP_ITER)
  t_ngrad2 = t_ngrad2 / (ITER_MAX - NB_WARMUP_ITER)
  t_ngrad3 = t_ngrad3 / (ITER_MAX - NB_WARMUP_ITER)
  t_ngrad4 = t_ngrad4 / (ITER_MAX - NB_WARMUP_ITER)

  t_cons_tens = t_cons_tens / (ITER_MAX - NB_WARMUP_ITER)

  t_gather1(:) = t_gather1(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_gather2(:) = t_gather2(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_gather3(:) = t_gather3(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_gather4(:) = t_gather4(:) / (ITER_MAX - NB_WARMUP_ITER)

  t_grad1(:) = t_grad1(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_grad2(:) = t_grad2(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_grad3(:) = t_grad3(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_grad4(:) = t_grad4(:) / (ITER_MAX - NB_WARMUP_ITER)

  t_scale1(:) = t_scale1(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_scale2(:) = t_scale2(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_scale3(:) = t_scale3(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_scale4(:) = t_scale4(:) / (ITER_MAX - NB_WARMUP_ITER)

  t_scatter1(:) = t_scatter1(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_scatter2(:) = t_scatter2(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_scatter3(:) = t_scatter3(:) / (ITER_MAX - NB_WARMUP_ITER)
  t_scatter4(:) = t_scatter4(:) / (ITER_MAX - NB_WARMUP_ITER)
  
  WRITE(6, *) "    "
  WRITE(6, *) "    "
  WRITE(6, *) "============================================================="
  WRITE(6, *) "============================================================="
  WRITE(6, *) "    "
  WRITE(6, *) "    "
  WRITE(6, *) "Number of iterations : ", ITER_MAX - NB_WARMUP_ITER

  WRITE(6, *) "Time full ngrad  :", t_ngrad1 + t_ngrad2 + t_ngrad3 + t_ngrad4
  WRITE(6, *) "Time cons_tens   :", t_cons_tens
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

  WRITE(6, *) "    "
  WRITE(6, *) "    "
  WRITE(6, *) "============================================================="
  WRITE(6, *) "============================================================="
  WRITE(6, *) "    "
  WRITE(6, *) "    "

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

  IF (BENCHMARK_FIRST_3_COLORS == .FALSE.) THEN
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

  WRITE(*, *) "========== Program finished =========="
  RETURN


END PROGRAM test
