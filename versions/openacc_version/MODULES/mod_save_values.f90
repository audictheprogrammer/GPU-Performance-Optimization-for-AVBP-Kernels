MODULE mod_save_values
IMPLICIT NONE
CONTAINS
  SUBROUTINE save_benchmark_color_groupped_by_routine_color(label, color, T1, T2, T3, T4)
    CHARACTER(len=*), INTENT(IN) :: label
    INTEGER, INTENT(IN) :: color
    DOUBLE PRECISION, DIMENSION(:), INTENT(IN) :: T1(:), T2(:), T3(:), T4(:)
    CHARACTER(len=120) :: filename
    INTEGER :: unit

    filename = "../../results/benchmark_color_" // TRIM(ADJUSTL(label)) // "_naive.txt"
    unit = 20

    OPEN(unit=unit, file=filename, status="replace", action="write")
    WRITE(unit, *) "# Benchmark color groupped by: ", TRIM(label)
    WRITE(unit, *) " "

    WRITE(unit,'(I0,1X,ES20.12)') 1, T1(color)
    WRITE(unit,'(I0,1X,ES20.12)') 2, T2(color)
    WRITE(unit,'(I0,1X,ES20.12)') 3, T3(color)
    WRITE(unit,'(I0,1X,ES20.12)') 4, T4(color)

    CLOSE(unit)
  END SUBROUTINE save_benchmark_color_groupped_by_routine_color


  SUBROUTINE save_benchmark_color_groupped_by_routine(label, T)
    ! IN/OUT.
    CHARACTER(len=*), INTENT(IN) :: label
    DOUBLE PRECISION, DIMENSION(:), INTENT(IN) :: T
    ! LOCAL.
    CHARACTER(len=120) :: filename
    INTEGER :: k, unit

    filename = "../../results/benchmark_color_" // TRIM(ADJUSTL(label)) // "_naive.txt"
    unit = 20

    OPEN(unit=unit, file=filename, status="replace")
    WRITE(unit, *) "# Benchmark color groupped by: ", TRIM(label)
    WRITE(unit, *) " "

    DO k = 1, SIZE(T)
      WRITE(unit,'(I0,1X,ES20.12)') k, T(k)
    END DO

    CLOSE(unit)
  END SUBROUTINE save_benchmark_color_groupped_by_routine



END MODULE mod_save_values
