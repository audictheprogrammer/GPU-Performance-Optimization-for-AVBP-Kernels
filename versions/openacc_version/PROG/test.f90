PROGRAM test
 
  USE mod_param_defs
  USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat
  USE mod_readers, ONLY: check_grid, check_file_for_after, check_grid_after_ngrad, check_grid_after_cons_tens
  USE mod_grid, ONLY: grid_t
  USE mod_ngrad, ONLY: ngrad
  USE mod_save_values, ONLY: save_values
  USE MPI, ONLY : MPI_WTIME
  USE NVTX
  USE mod_dump
  USE mod_coloring

  IMPLICIT NONE
 
  TYPE (grid_t) :: grid
  INTEGER :: kgroup, nvert, ng1, ng2, ng3, nglen
  DOUBLE PRECISION :: t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t1prec, t2prec, t3prec, t4prec, t5prec, t6prec
  DOUBLE PRECISION :: t7prec, t8prec, t9prec, t10prec, tgathprec, tgradprec, tscalprec, tscatprec
  INTEGER, PARAMETER :: NB_TEST_MAX = 1, ITER_MAX = 25
  CHARACTER (len = 32) :: arg
  INTEGER :: nb_test, uniti, nb_iter, i, debug_mode = 0
  CHARACTER (len = 256) :: type_test

  ! For cell-coloring variables.
  INTEGER(KIND=4), ALLOCATABLE :: cell_neighbors(:), cell_color(:), colored_cells(:), cell_neighbors_offset(:), colored_cells_offset(:)
  INTEGER, ALLOCATABLE :: dims_read(:)
  INTEGER :: ndim, nb_color, nb_cell, k
  LOGICAL, PARAMETER :: COMPUTE_CELLCELLS = .FALSE.
  LOGICAL, PARAMETER :: COMPUTE_COLORING = .FALSE.
  INTEGER :: mean
  INTEGER :: array(1:12*3)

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

    DO nb_iter=1, ITER_MAX
      IF (nb_iter == 6) THEN
        ! Warmup iterations: 5.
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

      IF (nb_iter == 1) THEN
        !$ACC ENTER DATA COPYIN(grid%ielno, grid%bnd%snc, grid%data_n%w, grid%data_n%grad_w, grid%data_n%w_spec, grid%data_n%grad_w_spec)
        !$ACC ENTER DATA COPYIN(grid%data_n%pressure, grid%data_n%grad_pressure, grid%data_n%temperature, grid%data_n%grad_temperature, grid%data_n%volninv)

        ! WRITE(*,*) "========== Program started =========="
        t1 = MPI_WTIME
        
        ! Compute or read the cell_neighbors array.
        IF (COMPUTE_CELLCELLS == .TRUE.) THEN
          CALL nvtxStartRange("Computation of cell_neighbors")
          CALL compute_cell_neighbors(grid, cell_neighbors, cell_neighbors_offset, nb_cell)
          CALL nvtxEndRange
        ELSE
          ! CALL read_int_array(cell_neighbors, dims_read, ndim, "cell_neighbors")
          ! CALL read_int_array(cell_neighbors_offset, dims_read, ndim, "cell_neighbors_offset")
          CALL read_int_array(cell_neighbors, dims_read, ndim, "cell_neighbors12")
          CALL read_int_array(cell_neighbors_offset, dims_read, ndim, "cell_neighbors_offset12")
        END IF

        t2 = MPI_WTIME
        WRITE(*,*) "-> cell_neighbors size : ", SIZE(cell_neighbors)
        WRITE(*,*) "-> cell_neighbors_offset size : ", SIZE(cell_neighbors_offset)
        WRITE(*,'(A,F10.4,A)') "<<< [compute_cell_neighbors] (elapsed: ", t2 - t1, " s)"
        WRITE(*,*)

        t1 = MPI_WTIME

        IF (COMPUTE_COLORING == .TRUE.) THEN
          ALLOCATE(cell_color(grid%ncell))
          CALL nvtxStartRange("Computation of coloring")
          CALL coloring(grid, cell_neighbors, cell_neighbors_offset, nb_cell, nb_color, cell_color, colored_cells, colored_cells_offset)
          CALL nvtxEndRange
        ELSE
          ! CALL read_int_array(cell_color, dims_read, ndim, "cell_color")
          ! CALL read_int_array(colored_cells, dims_read, ndim, "colored_cells")
          ! CALL read_int_array(colored_cells_offset, dims_read, ndim, "colored_cells_offset")
          CALL read_int_array(cell_color, dims_read, ndim, "cell_color12")
          CALL read_int_array(colored_cells, dims_read, ndim, "colored_cells12")
          CALL read_int_array(colored_cells_offset, dims_read, ndim, "colored_cells_offset12")

          nb_color = SIZE(colored_cells_offset) - 1
        END IF

        t2 = MPI_WTIME

        ! Compute some statistics about colored cells.
          mean = 0
        DO i = 1, nb_color
          mean = mean + colored_cells_offset(i+1) - colored_cells_offset(i)
          WRITE (*, '("<<< Color ", I2, ": ", I8)') i,  colored_cells_offset(i+1) - colored_cells_offset(i)
        END DO
        mean = mean / nb_color
        WRITE(*,'("-> Number of colors:", I0)') nb_color
        WRITE(*,'("-> Average number of colored cells per color: ", I0)') mean

        ! DEALLOCATE(cell_neighbors, cell_neighbors_offset)
        ! DEALLOCATE(cell_color, colored_cells, colored_cells_offset)


        WRITE(*,'(A,F10.4,A)') "<<< [coloring] (elapsed: ", t2 - t1, " s)"
        WRITE(*,*)
        ! WRITE(*,*) "========== Program finished =========="
        ! RETURN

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

      t1 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")

        WRITE(*,*) "========== Program started =========="

        DO i = 1, 12
          array(3*i - 2) = i
          array(3*i - 1) = i
          array(3*i - 0) = i
        END DO



        WRITE(*,*) "cell_color:"
        WRITE(*,'(*(I5))') cell_color   ! I5 = integer width, adjust if needed

        WRITE(*,*) "colored_cells:"
        WRITE(*,'(*(I5))') colored_cells

        WRITE(*,*) "colored_cells_offset:"
        WRITE(*,'(*(I5))') colored_cells_offset

        WRITE(*,*) "array before permutation:"
        WRITE(*,'(*(I5))') array

        CALL color_permutation(cell_color, colored_cells, colored_cells_offset, array, 3)

        WRITE(*,*) "array after permutation:"
        WRITE(*,'(*(I5))') array

        WRITE(*,*) "========== Program finished =========="
        RETURN







      DO k=1, nb_color
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, k)
        ng2   = grid%ngbegin(2, k)
        ng3   = grid%ngbegin(3, k)
        nglen = grid%nglength(k)
        CALL ngrad (grid, grid%neq, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(1), grid%data_n%w, grid%data_n%grad_w)
      END DO

      ! DO kgroup=1, grid%ngroup
      !   nvert = grid%nvert_max
      !   ng1   = grid%ngbegin(1, kgroup)
      !   ng2   = grid%ngbegin(2, kgroup)
      !   ng3   = grid%ngbegin(3, kgroup)
      !   nglen = grid%nglength(kgroup)
      !   CALL ngrad (grid, grid%neq, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(1), grid%data_n%w, grid%data_n%grad_w)
      ! END DO

      CALL nvtxEndRange
      t2 = MPI_WTIME
      t2 = t2 + t2prec - t1prec
      t3 = MPI_WTIME
      CALL nvtxStartRange("Computation of ngrad")
      
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, grid%neqs, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%w_spec, grid%data_n%grad_w_spec)
      END DO

      CALL nvtxEndRange
      t4 = MPI_WTIME
      t4 = t4 + t4prec - t3prec
      t5 = MPI_WTIME
      
      CALL nvtxStartRange("Computation of ngrad")
      DO kgroup=1, grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1, kgroup)
        ng2   = grid%ngbegin(2, kgroup)
        ng3   = grid%ngbegin(3, kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad (grid, 1, nvert, nglen, grid%ielno(ng2), grid%bnd%snc(ng3), grid%data_n%pressure, grid%data_n%grad_pressure)
      END DO
      
      CALL nvtxEndRange
      t6 = MPI_WTIME
      t6 = t6 + t6prec - t5prec
      t7 = MPI_WTIME
      
      CALL nvtxStartRange("Computation of ngrad")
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
      t8 = t8 + t8prec - t7prec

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

      IF (MODULO(10 * (nb_iter - 1), ITER_MAX) == 0) THEN
        WRITE (6, *) "    "
        WRITE (6, *) "============================================================="
        WRITE (6, *) "    "
        WRITE (6, *) "Iter: ", nb_iter 

        WRITE (6, *) "Time ngrad", t8-t7 + t6-t5 + t4-t3 + t2-t1 - t8prec + t7prec - t6prec + t5prec - t4prec + t3prec - t2prec + t1prec
        WRITE (6, '(1A21, 1D)') "   for w.          : ", t2-t1 - t2prec + t1prec
        WRITE (6, '(1A21, 1D)') "   for w_spec.     : ", t4-t3 - t4prec + t3prec
        WRITE (6, '(1A21, 1D)') "   for pressure    : ", t6-t5 - t6prec + t5prec
        WRITE (6, '(1A21, 1D)') "   for temperature : ", t8-t7 - t8prec + t7prec
        WRITE (6, '(1A21, 1D)') "Total time yo    : ", tscalprec
        WRITE (6, '(1A21, 1D)') "Total time mec    : ", tscal
        WRITE (6, '(1A21, 1D)') "Total time gather  : ", tgath - tgathprec
        WRITE (6, '(1A21, 1D)') "Total time grad    : ", tgrad - tgradprec
        WRITE (6, '(1A21, 1D)') "Total time scale   : ", tscal - tscalprec
        WRITE (6, '(1A21, 1D)') "Total time scatter : ", tscat - tscatprec
        WRITE (6, *) "Time cons_tens", t10-t9 - t10prec + t9prec
        WRITE (6, *) "Total time", t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1 - t10prec + t9prec - t8prec + t7prec - t6prec + t5prec - t4prec + t3prec - t2prec + t1prec
        WRITE (6, *) "    "
        WRITE (6, *) "============================================================="
        WRITE (6, *) "    "
      END IF

    END DO

    ! DEALLOCATE(cell_color)
    
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "ITER MAX - 5 : ", ITER_MAX - 5

    WRITE (6, *) "Time ngrad", (t8-t7 + t6-t5 + t4-t3 + t2-t1) / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "   for w.          : ", (t2-t1) / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "   for w_spec.     : ", (t4-t3) / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "   for pressure    : ", (t6-t5) / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "   for temperature : ", (t8-t7) / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "Total time gather  : ", tgath / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "Total time grad    : ", tgrad / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "Total time scale   : ", tscal / (ITER_MAX - 5)
    WRITE (6, '(1A21, 1D)') "Total time scatter : ", tscat / (ITER_MAX - 5)
    WRITE (6, *) "Time cons_tens", (t10-t9) / (ITER_MAX - 5)
    WRITE (6, *) "Total time", (t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1) / (ITER_MAX - 5)
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "

    type_test="default"
    CALL save_values (type_test, 7, nb_test, t2-t1, t4-t3, t6-t5, t8-t7, tgath, tgrad, tscal, tscat, t10-t9)
    CALL finalisation (grid)

  END DO


END PROGRAM test
