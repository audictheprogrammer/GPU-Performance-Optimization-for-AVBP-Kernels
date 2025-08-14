MODULE mod_readers
 
  USE mod_param_defs 
  USE mod_grid, ONLY: grid_t
  USE ieee_arithmetic, ONLY : ieee_is_nan

  IMPLICIT NONE

  INTERFACE read_file
    MODULE PROCEDURE read_file_1D_INT, read_file_2D_INT, read_file_1D_REAL, read_file_2D_REAL, read_file_3D_REAL
  END INTERFACE read_file

  INTERFACE read_file_txt
    MODULE PROCEDURE read_file_txt_2D_INT, read_file_txt_2D_REAL, read_file_txt_3D_REAL
  END INTERFACE read_file_txt

  INTERFACE check_file
    MODULE PROCEDURE check_file_2D_REAL, check_file_3D_REAL
  END INTERFACE check_file

  INTEGER :: error_count = 0
  INTEGER :: total_check = 0
  CHARACTER (len = 8) :: data_dir
  INTEGER :: data_dir_size
  INTEGER, PARAMETER :: number_max_error = 20

CONTAINS 

  SUBROUTINE read_file_1D_INT (data, file_path)

    IMPLICIT NONE

    CHARACTER (len = strl), INTENT (IN) :: file_path
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT (INOUT) :: data
    INTEGER, DIMENSION(:), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN (newunit=uniti, file=file_path, form = "unformatted")
    READ (uniti) ndim
    ALLOCATE (dims(ndim))
    READ (uniti) dims
    ALLOCATE (data(dims(1)))
    READ (uniti) data 
    CLOSE (uniti)
    DEALLOCATE (dims)

  END SUBROUTINE read_file_1D_INT

  SUBROUTINE read_file_2D_INT (data, file_path)

    IMPLICIT NONE

    CHARACTER (len = strl), INTENT (IN) :: file_path
    INTEGER, DIMENSION(:, :), ALLOCATABLE, INTENT (INOUT) :: data
    INTEGER, DIMENSION(:), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN (newunit=uniti, file=file_path, form = "unformatted")
    READ (uniti) ndim
    ALLOCATE (dims(ndim))
    READ (uniti) dims
    ALLOCATE (data(dims(1), dims(2)))
    READ (uniti) data 
    CLOSE (uniti)
    DEALLOCATE (dims)

  END SUBROUTINE read_file_2D_INT

  SUBROUTINE read_file_1D_REAL (data, file_path)

    IMPLICIT NONE

    CHARACTER (len = strl), INTENT (IN) :: file_path
    REAL(pr), DIMENSION(:), ALLOCATABLE, INTENT (INOUT) :: data
    INTEGER, DIMENSION(:), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim

    OPEN (newunit=uniti, file=file_path, form = "unformatted")
    READ (uniti) ndim
    ALLOCATE (dims(ndim))
    READ (uniti) dims
    ALLOCATE (data(dims(1)))
    READ (uniti) data 
    CLOSE (uniti)
    DEALLOCATE (dims)

  END SUBROUTINE read_file_1D_REAL

  SUBROUTINE read_file_2D_REAL (data, file_path)

    IMPLICIT NONE

    CHARACTER (len = strl), INTENT (IN) :: file_path
    REAL(pr), DIMENSION(:, :), ALLOCATABLE, INTENT (INOUT) :: data
    INTEGER, DIMENSION(:), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN (newunit=uniti, file=file_path, form = "unformatted")
    READ (uniti) ndim
    ALLOCATE (dims(ndim))
    READ (uniti) dims
    ALLOCATE (data(dims(1), dims(2)))
    READ (uniti) data
    CLOSE (uniti)
    DEALLOCATE (dims)

  END SUBROUTINE read_file_2D_REAL

  SUBROUTINE read_file_3D_REAL (data, file_path)

    IMPLICIT NONE

    CHARACTER (len = strl), INTENT (IN) :: file_path
    REAL(pr), DIMENSION(:, :, :), ALLOCATABLE, INTENT (INOUT) :: data
    INTEGER, DIMENSION(:), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim

    OPEN (newunit=uniti, file=file_path, form = "unformatted")
    READ (uniti) ndim
    ALLOCATE (dims(ndim))
    READ (uniti) dims
    ALLOCATE (data(dims(1), dims(2), dims(3)))
    READ (uniti) data
    CLOSE (uniti)
    DEALLOCATE (dims)
  END SUBROUTINE read_file_3D_REAL

  FUNCTION read_grid
    IMPLICIT NONE

    TYPE(grid_t) :: read_grid
    INTEGER :: erreur, uniti
    CHARACTER (len=strl) :: junk, file_path

    OPEN (newunit=uniti, file="../../data/"//data_dir(:data_dir_size)//"grid.txt", iostat=erreur)
    IF (erreur == 0) THEN
      READ (uniti, *) junk, read_grid%ndim
      READ (uniti, *) junk, read_grid%neq
      READ (uniti, *) junk, read_grid%neqs
      READ (uniti, *) junk, read_grid%neqfic
      READ (uniti, *) junk, read_grid%neq_tpf
      READ (uniti, *) junk, read_grid%ngroup
      READ (uniti, *) junk, read_grid%nnode
      READ (uniti, *) junk, read_grid%ncell
      READ (uniti, *) junk, read_grid%ntvert
      READ (uniti, *) junk, read_grid%ntvertd
      READ (uniti, *) junk, read_grid%nvert_max
      file_path = "../../data/"//data_dir(:data_dir_size)//"ngbegin.int"
      CALL read_file(read_grid%ngbegin, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"temperature.real"
      CALL read_file(read_grid%data_n%temperature, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"grad_temperature.real"
      CALL read_file(read_grid%data_n%grad_temperature, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"pressure.real"
      CALL read_file(read_grid%data_n%pressure, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"grad_pressure.real"
      CALL read_file(read_grid%data_n%grad_pressure, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"w.real"
      CALL read_file(read_grid%data_n%w, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w.real"
      CALL read_file(read_grid%data_n%grad_w, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"w_spec.real"
      CALL read_file(read_grid%data_n%w_spec, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec.real"
      CALL read_file(read_grid%data_n%grad_w_spec, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"ielno.int"
      CALL read_file (read_grid%ielno, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"nglength.int"
      CALL read_file (read_grid%nglength, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"snc.real"
      CALL read_file (read_grid%bnd%snc, file_path)
      file_path = "../../data/"//data_dir(:data_dir_size)//"volninv.real"
      CALL read_file (read_grid%data_n%volninv, file_path)
    ELSE
      PRINT *, "Problème ouverture ", erreur
    END IF
    CLOSE (uniti)
  END FUNCTION read_grid

SUBROUTINE read_file_txt_2D_INT(data, file_path, debug_mode)
  IMPLICIT NONE
  CHARACTER (len=strl), INTENT (IN)         :: file_path
  INTEGER, DIMENSION (:, :), INTENT (IN)    :: data
  INTEGER, INTENT (IN)                      :: debug_mode

  INTEGER :: unit_id, i, j, expected_value, io_status
  CHARACTER(len=strl) :: line

  io_status = 0
  OPEN (newunit=unit_id, file=file_path)
  READ (unit_id, iostat=io_status, *) i, j, expected_value
  DO WHILE (io_status == 0)
    IF (data(i, j) /= expected_value) THEN
      error_count = error_count + 1
      IF (debug_mode >= 2) THEN
        PRINT '(A, A)', "Error in read_file_txt_2D_INT, filename:", file_path
        PRINT '(A, I12, A, I12)', "Read value =", data(i, j), ", Expected value =", expected_value
        RETURN
      END IF
    END IF
    READ (unit_id, iostat=io_status, *) i, j, expected_value
  END DO
  CLOSE (unit_id)
END SUBROUTINE read_file_txt_2D_INT

  SUBROUTINE read_file_txt_2D_REAL(data, file_path, debug_mode, eps)
    IMPLICIT NONE
    CHARACTER (len = strl), INTENT (IN)     :: file_path
    REAL(pr), DIMENSION (:, :), INTENT (IN) :: data
    INTEGER, INTENT (IN)                    :: debug_mode
    REAL(pr), INTENT (IN)                   :: eps
    REAL(pr)                                :: expected_value, absolute_err
    INTEGER                                 :: uniti, i, j, error_code

    error_code = 0
    OPEN (newunit=uniti, file=file_path)
    READ (uniti, iostat=error_code, *) i, j, expected_value
    DO WHILE (error_code == 0)
      absolute_err = ABS(data(i, j) - expected_value)
      IF (absolute_err > eps) THEN
        error_count = error_count + 1
        IF (debug_mode == 2) THEN
          PRINT '(A, A)', "Error in read_file_txt_2D_REAL, filename:", file_path
          PRINT '(A, ES12.4, A, ES12.4)', "Read value =", data(i, j), ", Expected value =", expected_value
          RETURN
        END IF
      END IF
      READ (uniti, iostat=error_code, *) i, j, expected_value
    END DO
    CLOSE (uniti)
  END SUBROUTINE read_file_txt_2D_REAL

  SUBROUTINE read_file_txt_3D_REAL (data, file_path, debug_mode, eps)
    IMPLICIT NONE
    CHARACTER (len = strl), INTENT (IN)       :: file_path
    REAL(pr), DIMENSION(:, :, :), INTENT (IN) :: data
    INTEGER, INTENT(IN)                       :: debug_mode
    REAL(pr), INTENT(in)                      :: eps
    REAL(pr)                                  :: expected_value, absolute_err
    INTEGER                                   :: uniti, i, j, k, error_code

    error_code = 0
    OPEN (newunit=uniti, file=file_path)
    READ (uniti, iostat=error_code, *) i, j, k, expected_value
    DO WHILE (error_code == 0)
      absolute_err = ABS(data(i, j, k) - expected_value)
      IF (absolute_err > eps) THEN
        error_count = error_count + 1
        IF (debug_mode == 2) THEN
          PRINT '(A, A)', "Error in read_file_txt_3D_REAL, filename:", file_path
          PRINT '(A, ES12.4, A, ES12.4)', "Read value =", data(i, j, k), ", Expected value =", expected_value
          RETURN
        END IF
      END IF
      READ (uniti, iostat=error_code, *) i, j, k, expected_value
    END DO
    CLOSE (uniti)
  END SUBROUTINE read_file_txt_3D_REAL

  SUBROUTINE check_grid (grid, debug_mode)
    IMPLICIT NONE
    TYPE(grid_t) :: grid
    CHARACTER (len=strl) :: file_path
    INTEGER, INTENT (IN) :: debug_mode

    ! Checking grad_w
    PRINT *, "Checking grad_w"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w.real.txt"
    CALL read_file_txt(grid%data_n%grad_w, file_path, debug_mode, eps6)

    ! Checking grad_w_spec.real
    PRINT *, "Checking grad_w_spec"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec.real.txt"
    CALL read_file_txt(grid%data_n%grad_w_spec, file_path, debug_mode, eps6)

    ! Checking ngbegin.int
    PRINT *, "Checking ngbegin"
    file_path = "../../data/"//data_dir(:data_dir_size)//"ngbegin.int.txt"
    CALL read_file_txt(grid%ngbegin, file_path, debug_mode)

    ! Checking w.real
    PRINT *, "Checking w"
    file_path = "../../data/"//data_dir(:data_dir_size)//"w.real.txt"
    CALL read_file_txt(grid%data_n%w, file_path, debug_mode, eps6)

    ! Checking w_spec.real
    PRINT *, "Checking w_spec"
    file_path = "../../data/"//data_dir(:data_dir_size)//"w_spec.real.txt"
    CALL read_file_txt(grid%data_n%w_spec, file_path, debug_mode, eps6)

  END SUBROUTINE check_grid


  SUBROUTINE check_file_for_after (debug_mode)
    IMPLICIT NONE
    CHARACTER (len = strl) :: file_path
    REAL(pr), DIMENSION(:, :, :), ALLOCATABLE :: data
    INTEGER, INTENT (IN) :: debug_mode

    PRINT *, "Checking grad_w_after_cons_tens"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_after_cons_tens.real"
    CALL read_file (data, file_path)
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_after_cons_tens.real.txt"
    CALL read_file_txt (data, file_path, debug_mode, eps6)
    DEALLOCATE (data)
    
    PRINT *, "Checking grad_w_after_ngrad"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_after_ngrad.real"
    CALL read_file (data, file_path)
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_after_ngrad.real.txt"
    CALL read_file_txt (data, file_path, debug_mode, eps6)
    DEALLOCATE (data)

    PRINT *, "Checking grad_w_spec_after_cons_tens"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec_after_cons_tens.real"
    CALL read_file (data, file_path)
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec_after_cons_tens.real.txt"
    CALL read_file_txt (data, file_path, debug_mode, eps6)
    DEALLOCATE (data)

    PRINT *, "Checking grad_w_spec_after_ngrad"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec_after_ngrad.real"
    CALL read_file (data, file_path)
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec_after_ngrad.real.txt"
    CALL read_file_txt (data, file_path, debug_mode, eps6)
    DEALLOCATE (data)
    

  END SUBROUTINE check_file_for_after

  SUBROUTINE check_file_2D_REAL(data2, filepath1, eps, eta, debug_mode)
    ! Check if both files contains the same values.
    ! The variables ending with a 2, corresponds to data that need to be tested.
    ! And variables ending with a 1, corresponds to correct data.
    IMPLICIT NONE
    CHARACTER (len=strl), INTENT(IN) :: filepath1
    REAL(pr), DIMENSION(:, :), INTENT(IN) :: data2
    REAL(pr), INTENT(IN) :: eps, eta

    REAL(pr), DIMENSION(:, :), ALLOCATABLE :: data1
    REAL(pr) :: relative_err, absolute_err
    INTEGER :: x, y, nbr_previous_err, debug_mode
    INTEGER, DIMENSION(2) :: size1, size2

    nbr_previous_err = error_count

    CALL read_file(data1, filepath1)
    
    size1 = shape(data1)
    size2 = shape(data2)

    ! Assert dimensions between both files.
    IF (size1(1) /= size2(1) .OR. &
        size1(2) /= size2(2)) THEN

      error_count = error_count + 1
      PRINT *, "Error", error_count, " : Dimension not matched :: data1 : ", data1, &
              " / data2 : ", data2
      DEALLOCATE (data1)
      RETURN

    END IF

    ! Assert same content in both files.
    DO x=1, size1(1)
      DO y=1, size1(2)
        total_check = total_check + 1

        ! Check if the first file doesn't include a NaN number.
        IF (ieee_is_nan(data1(x, y))) THEN
          error_count = error_count + 1
          PRINT *, "Error", error_count, " : Generated data", x, y, "is NaN"
          DEALLOCATE (data1)
          RETURN 
        END IF
        
        ! Check if the second file doesn't include a NaN number.
        IF (ieee_is_nan(data2(x, y))) THEN
          error_count = error_count + 1
          PRINT *, "Error", error_count, " : Computed data", x, y, "is NaN"
          DEALLOCATE (data1)
          RETURN
        END IF

        ! Check relative and absolute difference.
        absolute_err = ABS(data1(x, y) - data2(x, y))
        relative_err = absolute_err / ABS(data1(x, y))

        IF (absolute_err > eps .OR. relative_err > eta) THEN
          error_count = error_count + 1
          IF (absolute_err > eps .AND. debug_mode == 2) THEN
            ! PRINT '(A, I, A, ES12.4)', 'Error count :', error_count, ', Absolute error:', absolute_err
          END IF
          IF (relative_err > eta .AND. data1(x, y) /= 0 .AND. data2(x, y) /= 0 .AND. debug_mode == 2) THEN
            ! PRINT '(A, I, A, ES12.4)', 'Error count :', error_count, ', Absolute error:', relative_err
          END IF
          IF (debug_mode == 2) THEN
            PRINT '(A, A)', 'Filename: ', filepath1
            PRINT '(A, ES12.4, A, ES12.4)', 'Computed value :', data2(x, y), ', Expected value :', data1(x, y)
            PRINT '(A, I0, A, I0, A)', 'Index (', x, ", ", y, ")"
            RETURN
          END IF
        END IF

      END DO
    END DO

    DEALLOCATE (data1)

  END SUBROUTINE check_file_2D_REAL

  SUBROUTINE check_file_3D_REAL(data2, filepath1, eps, eta, debug_mode)
    ! Check if both files contains the same values.
    ! The variables ending with a 2, corresponds to data that need to be tested.
    ! And variables ending with a 1, corresponds to correct data.
    IMPLICIT NONE
    CHARACTER(len=strl), INTENT(IN) :: filepath1
    REAL(pr), DIMENSION(:, :, :), INTENT(IN) :: data2
    REAL(pr), INTENT(IN) :: eps, eta

    REAL(pr), DIMENSION(:, :, :), ALLOCATABLE :: data1
    REAL(pr) :: relative_err, absolute_err
    INTEGER :: x, y, z, nbr_previous_err, debug_mode
    INTEGER, DIMENSION(3) :: size1, size2

    nbr_previous_err = error_count

    CALL read_file(data1, filepath1)
    
    size1 = shape(data1)
    size2 = shape(data2)

    ! Assert dimensions between both files.
    IF (size1(1) /= size2(1) .OR. &
        size1(2) /= size2(2) .OR. &
        size1(3) /= size2(3)) THEN

      error_count = error_count + 1
      PRINT *, "Error", error_count, " : Dimension not matched :: size1 : ", size1, &
              " / size2 : ", size2
              
      DEALLOCATE (data1)
      RETURN

    END IF

    ! Assert same content in both files.
    DO x=1, size1(1)
      DO y=1, size1(2)
        DO z=1, size1(3)
          total_check = total_check + 1

          ! Check if the first file doesn't include a NaN number.
          IF (ieee_is_nan(data1(x, y, z))) THEN
            error_count = error_count + 1
            PRINT *, "Error", error_count, " : Generated data", x, y, z, "is NaN"
            DEALLOCATE (data1)
            RETURN 
          END IF
          
          ! Check if the second file doesn't include a NaN number.
          IF (ieee_is_nan(data2(x, y, z))) THEN
            error_count = error_count + 1
            PRINT *, "Error", error_count, " : Computed data", x, y, z, "is NaN"
            DEALLOCATE (data1)
            RETURN
          END IF

          ! Check relative and absolute errors.
          absolute_err = ABS(data1(x, y, z) - data2(x, y, z))
          relative_err = absolute_err / MAX(ABS(data1(x, y, z)), ABS(data2(x, y, z)), eps)
          
          IF (absolute_err > eps .OR. relative_err > eta) THEN
            error_count = error_count + 1
            IF (absolute_err > eps .AND. debug_mode == 2) THEN
              ! PRINT '(A, I, A, ES12.4)', 'Error count :', error_count, ', Absolute error:', absolute_err
            END IF
            IF (relative_err > eta .AND. data1(x, y, z) /= 0 .AND. data2(x, y, z) /= 0 .AND. debug_mode == 2) THEN
              ! PRINT '(A, I, A, ES12.4)', 'Error count :', error_count, ', Relative error:', relative_err
            END IF
            IF (debug_mode == 2) THEN
              PRINT '(A, A)', 'Filename: ', filepath1
              PRINT '(A, ES12.4, A, ES12.4)', 'Computed value :', data2(x, y, z), ', Expected value :', data1(x, y, z)
              PRINT '(A, I0, A, I0, A, I0 A)', 'Index (', x, ", ", y, ",", z, ")"
              RETURN
            END IF
          END IF

        END DO
      END DO
    END DO

    DEALLOCATE (data1)
  END SUBROUTINE check_file_3D_REAL

  SUBROUTINE check_grid_after_ngrad (grid, debug_mode)
    IMPLICIT NONE
    TYPE(grid_t) :: grid
    CHARACTER (len = strl) :: file_path
    INTEGER :: debug_mode

    ! Checking grad_pressure_after_ngrad.real
    PRINT *, "CHECKING GRAD_PRESSURE_AFTER_NGRAD"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_pressure_after_ngrad.real"
    CALL check_file(grid%data_n%grad_pressure, file_path, eps6, percent, debug_mode)

    ! Checking grad_temperature_after_ngrad.real
    PRINT *, "CHECKING GRAD_TEMPERATURE_AFTER_NGRAD"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_temperature_after_ngrad.real"
    CALL check_file(grid%data_n%grad_temperature, file_path, eps6, percent, debug_mode)

    ! Checking grad_w_after_ngrad.real
    PRINT *, "CHECKING GRAD_W_AFTER_NGRAD"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_after_ngrad.real"
    CALL check_file(grid%data_n%grad_w, file_path, eps6, percent, debug_mode)

    ! Checking grad_w_spec_after_ngrad.real
    PRINT *, "CHECKING GRAD_W_SPEC_AFTER_NGRAD"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec_after_ngrad.real"
    CALL check_file(grid%data_n%grad_w_spec, file_path, eps6, percent, debug_mode)

  END SUBROUTINE check_grid_after_ngrad

  SUBROUTINE check_grid_after_cons_tens (grid, debug_mode)
    IMPLICIT NONE
    TYPE(grid_t) :: grid
    CHARACTER (len = strl) :: file_path
    INTEGER :: debug_mode

    ! Checking grad_pressure_after_cons_tens.real
    PRINT *, "CHECKING GRAD_PRESSURE_AFTER_CONS_TENS"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_pressure_after_cons_tens.real"
    CALL check_file(grid%data_n%grad_pressure, file_path, eps6, percent, debug_mode)

    ! Checking grad_temperature_after_cons_tens.real
    PRINT *, "CHECKING GRAD_TEMPERATURE_AFTER_CONS_TENS"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_temperature_after_cons_tens.real"
    CALL check_file(grid%data_n%grad_temperature, file_path, eps6, percent, debug_mode)

    ! Checking grad_w_after_cons_tens.real
    PRINT *, "CHECKING GRAD_W_AFTER_CONS_TENS"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_after_cons_tens.real"
    CALL check_file(grid%data_n%grad_w, file_path, eps6, percent, debug_mode)

    ! Checking grad_w_spec_after_cons_tens.real
    PRINT *, "CHECKING GRAD_W_SPEC_AFTER_CONS_TENS"
    file_path = "../../data/"//data_dir(:data_dir_size)//"grad_w_spec_after_cons_tens.real"
    CALL check_file(grid%data_n%grad_w_spec, file_path, eps6, percent, debug_mode)

  END SUBROUTINE check_grid_after_cons_tens

END MODULE mod_readers

