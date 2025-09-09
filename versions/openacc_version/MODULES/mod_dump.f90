MODULE mod_dump
  USE mod_param_defs, ONLY: pr, eps6
  IMPLICIT NONE
  INTEGER :: ncgroup = 1

CONTAINS

  FUNCTION full_path(file_name) RESULT(full_file_path)
    CHARACTER(LEN=*), INTENT(IN) :: file_name
    CHARACTER(LEN=100) :: full_file_path
    CHARACTER(LEN=50) :: folder_name

    WRITE(folder_name,"(I0)") ncgroup
    CALL SYSTEM("mkdir -p "//TRIM(folder_name))
    full_file_path = TRIM(folder_name)//"/"//file_name
  END FUNCTION full_path


  SUBROUTINE dump_int_array(ndim, dims, array, file_name)
    INTEGER(KIND=4), INTENT(IN) :: ndim
    INTEGER(KIND=4), INTENT(IN) :: dims(1:ndim)
    INTEGER(KIND=4), INTENT(IN) :: array(*)
    CHARACTER(LEN=*), INTENT(IN) :: file_name
    INTEGER :: file_unit = 12
    INTEGER(KIND=4) :: total_size

    OPEN(NEWUNIT=file_unit, FILE=full_path(file_name//'.int'), FORM='unformatted', STATUS='replace')
    WRITE(file_unit) ndim
    WRITE(file_unit) dims(:)
    total_size = PRODUCT(dims)
    WRITE(file_unit) array(1:total_size)
    CLOSE(file_unit)

  END SUBROUTINE dump_int_array


  SUBROUTINE dump_real_array(ndim, dims, array, file_name)
    INTEGER(KIND=4), INTENT(IN) :: ndim
    INTEGER(KIND=4), INTENT(IN) :: dims(1:ndim)
    REAL(pr), INTENT(IN) :: array(*)
    CHARACTER(LEN=*), INTENT(IN) :: file_name
    INTEGER :: file_unit = 12
    INTEGER(KIND=4) :: total_size

    OPEN(NEWUNIT=file_unit, FILE=full_path(file_name//'.real'), FORM='unformatted', STATUS='replace')
    WRITE(file_unit) ndim
    WRITE(file_unit) dims(:)
    total_size = PRODUCT(dims)
    WRITE(file_unit) array(1:total_size)
    CLOSE(file_unit)

  END SUBROUTINE dump_real_array


  SUBROUTINE read_int_array(array, dims_out, ndim_out, file_name)
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: array(:)
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: dims_out(:)
    INTEGER(KIND=4), INTENT(OUT) :: ndim_out
    CHARACTER(LEN=*), INTENT(IN) :: file_name

    INTEGER(KIND=4) total_size
    INTEGER :: file_unit = 12
    CHARACTER(LEN=100) :: file_path

    file_path = full_path(file_name//'.int')
    OPEN(NEWUNIT=file_unit, FILE=TRIM(file_path), FORM='unformatted', STATUS='old')

    READ(file_unit) ndim_out
    ALLOCATE(dims_out(ndim_out))
    READ(file_unit) dims_out

    total_size = PRODUCT(dims_out)
    ALLOCATE(array(total_size))
    READ(file_unit) array
    CLOSE(file_unit)

  END SUBROUTINE read_int_array



  SUBROUTINE read_real_array(array_out, dims_out, ndim_out, file_name)
    REAL(pr), ALLOCATABLE, INTENT(OUT) :: array_out(:,:,:)
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: dims_out(:)
    INTEGER(KIND=4), INTENT(OUT) :: ndim_out
    CHARACTER(LEN=*), INTENT(IN) :: file_name

    INTEGER(KIND=4) :: total_size
    REAL(pr), ALLOCATABLE :: array_flat(:)
    INTEGER :: file_unit
    CHARACTER(LEN=100) :: file_path

    file_path = full_path(TRIM(file_name)//'.real')

    OPEN(NEWUNIT=file_unit, FILE=TRIM(file_path), FORM='unformatted', STATUS='old')

    READ(file_unit) ndim_out
    ALLOCATE(dims_out(ndim_out))
    READ(file_unit) dims_out

    total_size = PRODUCT(dims_out)
    ALLOCATE(array_flat(total_size))
    READ(file_unit) array_flat
    CLOSE(file_unit)

    ! Reshape dim=1,2,3.
    SELECT CASE (ndim_out)
      CASE (1)
        ALLOCATE(array_out(dims_out(1),1,1))
        array_out(:,1,1) = array_flat
      CASE (2)
        ALLOCATE(array_out(dims_out(1), dims_out(2),1))
        array_out(:,:,1) = RESHAPE(array_flat, [dims_out(1), dims_out(2)])
      CASE (3)
        ALLOCATE(array_out(dims_out(1), dims_out(2), dims_out(3)))
        array_out = RESHAPE(array_flat, [dims_out(1), dims_out(2), dims_out(3)])
      CASE DEFAULT
        PRINT *, 'Error: ndim_out > 3 not supported.'
        STOP
    END SELECT

    DEALLOCATE(array_flat)

  END SUBROUTINE read_real_array

  SUBROUTINE check_real_array(array, file_name)
    IMPLICIT NONE
    REAL(pr), INTENT(IN), ALLOCATABLE :: array(:,:,:)
    CHARACTER(LEN=*), INTENT(IN) :: file_name

    REAL(pr), ALLOCATABLE :: array_saved(:,:,:)
    INTEGER(KIND=4), ALLOCATABLE :: dims_saved(:)
    INTEGER(KIND=4) :: ndim_saved
    REAL(pr) :: max_diff

    CALL read_real_array(array_saved, dims_saved, ndim_saved, file_name)

    IF (ndim_saved < 1 .OR. ndim_saved > 3) THEN
        PRINT *, 'Error: ndim_saved = ', ndim_saved, ' not supported.'
        RETURN
    END IF

    ! Check shape and compute max difference.
    SELECT CASE(ndim_saved)
      CASE(1)
        IF (SIZE(array,1) /= dims_saved(1)) THEN
            PRINT *, 'Dimensions do not match for ', file_name
            RETURN
        END IF
        max_diff = MAXVAL(ABS(array(:,1,1) - array_saved(:,1,1)))
      CASE(2)
        IF (ANY([SIZE(array,1), SIZE(array,2)] /= dims_saved(1:2))) THEN
            PRINT *, 'Dimensions do not match for ', file_name
            RETURN
        END IF
        max_diff = MAXVAL(ABS(array(:,:,1) - array_saved(:,:,1)))
      CASE(3)
        IF (ANY(SHAPE(array) /= dims_saved)) THEN
            PRINT *, 'Dimensions do not match for ', file_name
            RETURN
        END IF
        max_diff = MAXVAL(ABS(array - array_saved))
    END SELECT

    ! Print result.
    WRITE(*,'("-> ", A16, ": max_diff =", ES16.8)') TRIM(file_name), max_diff


  END SUBROUTINE check_real_array


  
END MODULE mod_dump
