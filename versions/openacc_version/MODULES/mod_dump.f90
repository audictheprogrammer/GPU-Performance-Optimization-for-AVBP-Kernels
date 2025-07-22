MODULE mod_dump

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
  
END MODULE mod_dump
