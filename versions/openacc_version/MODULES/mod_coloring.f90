!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================
MODULE mod_coloring

  USE mod_grid, ONLY: grid_t, pr
  USE mod_dump
  IMPLICIT NONE
  
CONTAINS

  SUBROUTINE compute_cell_neighbors (grid, cell_neighbors1D, offset, nb_cell)
  !
  !***********************************************************************
  !
  !     Purpose:  Given a map cell/nodes, constructs the cell/cells.
  !
  !     Params:
  !
  !     Input:    `grid' corresponds to the entire grid.
  !               `grid%ielno' corresponds to the map: cell/nodes.
  !
  !     Output:   `cell_neighbors(:)' corresponds to the map: cell/cells. 
  !               `offset(:)' contains the index information.
  !               `nb_cell' corresponds to the size of the cell_neighbors.
  !
  !     Local:
  !
  !     Notes:    To access the neighbors of cell_i:
  !               [cell_neighbors(offset(i)+1), cell_neighbors(offset(i+1))]
  !
  !     Authors:  Audic XU
  !
  !     Checked:
  !
  !     Last modified: 13/08/2025
  !
  !***********************************************************************
  !
    USE mod_grid, only: grid_t
    USE mod_dump
    IMPLICIT NONE

    ! In/out variables.
    TYPE(grid_t), INTENT(IN) :: grid
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: cell_neighbors1D(:)
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: offset(:)
    INTEGER, INTENT(OUT) :: nb_cell
    ! Local variables.
    INTEGER(KIND=4), ALLOCATABLE :: cell_neighbors2D(:, :)
    INTEGER :: i, j, k_i, k_j, N
    INTEGER :: map(1:4 * grid%ncell)
    LOGICAL :: cond
    INTEGER :: count_neighbor, max_neighbor
    ! Dump files variables.
    INTEGER :: dims1D(1)
    INTEGER :: unit_tmp
    CHARACTER(LEN=100) :: filename

    ! Initialisation
    N = grid%ncell
    map = grid%ielno
    nb_cell = 0
    max_neighbor = 0

    ALLOCATE(cell_neighbors2D(N, 114)) !113 is the maximum number of neighbors of a cell.
    cell_neighbors2D(:, :) = 0

    WRITE(*,*) ">>> [compute_cell_neighbors2D]"
    WRITE(*,'(A,I10)') "-> Number of cells              : ", grid%ncell
    WRITE(*,'(A,I10)') "-> Allocated cell_neighbors size: ", SIZE(cell_neighbors2D)


    !$ACC PARALLEL LOOP GANG VECTOR COPY(cell_neighbors2D(:, :), map(:))
    DO i = 1, N
      count_neighbor = 0
      !$ACC LOOP SEQ
      DO j = 1, N
          IF (j == i) THEN
            CYCLE
          END IF
          cond = .TRUE.
          ! cell_i and cell_j share nodes?
          DO k_i = 1, 4
              DO k_j = 1, 4
                  IF (map(k_i + (i - 1) * 4) == map(k_j + (j - 1) * 4)) THEN
                    cond = .FALSE.
                  END IF
              END DO
          END DO

          IF (cond == .FALSE.) THEN
            cell_neighbors2D(i, 1) = cell_neighbors2D(i, 1) + 1
            ! count_neighbor = count_neighbor + 1
            cell_neighbors2D(i, 1 + cell_neighbors2D(i, 1)) = j

            ! IF (max_neighbor < count_neighbor) THEN
            !   max_neighbor = count_neighbor
            ! END IF
          END IF

      END DO
    END DO

    ! Constructing offset.
    ALLOCATE(offset(N + 1))
    offset(1) = 0

    DO i = 1, N
      offset(i + 1) = offset(i) + cell_neighbors2D(i, 1)
    END DO

    ! Constructing cell_neighbors1D.
    ALLOCATE(cell_neighbors1D(offset(N+1))) ! This is the exact number of required size.

    DO i=1, N
      DO j=1, cell_neighbors2D(i, 1)
        cell_neighbors1D(offset(i) + j) = cell_neighbors2D(i, j + 1)
      END DO
    END DO

    DEALLOCATE(cell_neighbors2D)
    nb_cell = offset(N+1)

    WRITE(*,'(A)') "-> Writing binary file 1..."
    dims1D(1) =  offset(N+1)
    CALL dump_int_array(1, dims1D, cell_neighbors1D, 'cell_neighbors_reverse_gpu_113')

    WRITE(*,'(A)') "-> Writing binary file 2..."
    dims1D(1) =  N+1
    CALL dump_int_array(1, dims1D, offset, 'cell_neighbors_reverse_gpu_113')

    WRITE(*,'(A,I10)') "-> Allocated offset size     : ", SIZE(offset)
    WRITE(*,'(A,I10)') "-> Reallocated cell_neighbors size : ", SIZE(cell_neighbors1D)
    ! WRITE(*,'(A,I10)') "-> Max neighbors per cell : ", max_neighbor

  END SUBROUTINE compute_cell_neighbors

  ! SUBROUTINE compute_cell_neighbors (grid, cell_neighbors, offset, nb_cell)
  ! !
  ! !***********************************************************************
  ! !
  ! !    Purpose:  Given a map cell/nodes, constructs the cell/cells.
  ! !
  ! !     Params :  
  ! !
  ! !     Input:    `grid' corresponds to the entire grid.
  ! !               `grid%ielno' corresponds to the map: cell/nodes.
  ! !   
  ! !     Output:   `cell_neighbors(:)' corresponds to the map: cell/cells. 
  ! !               `offset(:)' contains the index information.
  ! !               `nb_cell' corresponds to the size of the cell_neighbors.
  ! !
  ! !     Local:
  ! !
  ! !     Notes:    To access the neighbors of cell_i:
  ! !               [cell_neighbors(offset(i)+1), cell_neighbors(offset(i+1))]
  ! !
  ! !     Authors:  Audic XU
  ! !
  ! !     Checked:
  ! !
  ! !     Last modified: 01/08/2025
  ! !
  ! !***********************************************************************
  ! !
  !   USE mod_grid, only: grid_t
  !   USE mod_dump
  !   IMPLICIT NONE

  !   ! In/out variables.
  !   TYPE(grid_t), INTENT(IN) :: grid
  !   INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: cell_neighbors(:)
  !   INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: offset(:)
  !   INTEGER, INTENT(OUT) :: nb_cell
  !   ! Local variables.
  !   INTEGER(KIND=4), ALLOCATABLE :: tmp(:)
  !   INTEGER :: i, j, k_i, k_j, N
  !   INTEGER :: map(1:grid%ncell * 4)
  !   LOGICAL :: cond
  !   INTEGER :: count_neighbor, max_neighbor
  !   ! Dump files variables.
  !   INTEGER :: dims1D(1)
  !   INTEGER :: unit_tmp
  !   CHARACTER(LEN=100) :: filename

  !   ! Initialisation
  !   N = grid%ncell
  !   map = grid%ielno
  !   nb_cell = 0
  !   max_neighbor = 0

  !   ALLOCATE(cell_neighbors(N * 100))
  !   ALLOCATE(offset(N + 1))
  !   cell_neighbors(:) = 0
  !   offset(:) = 0

  !   WRITE(*,*) ">>> [compute_cell_neighbors]"
  !   WRITE(*,'(A,I10)') "  -> Number of cells           : ", grid%ncell
  !   WRITE(*,'(A,I10)') "  -> Allocated cell_neighbors size : ", SIZE(cell_neighbors)
  !   WRITE(*,'(A,I10)') "  -> Allocated offset size     : ", SIZE(offset)

  !   DO i = 1, N
  !     count_neighbor = 0
  !     DO j = 1, N
  !         IF (j == i) THEN
  !           CYCLE
  !         END IF
  !         cond = .TRUE.
  !         ! cell_i and cell_j share nodes?
  !         DO k_i = 1, 4
  !             DO k_j = 1, 4
  !                 IF (map(i + (k_i - 1) * N) == map(j + (k_j - 1) * N)) THEN
  !                     cond = .FALSE.
  !                 END IF
  !             END DO
  !         END DO

  !         IF (cond == .FALSE.) THEN
  !           nb_cell = nb_cell + 1
  !           count_neighbor = count_neighbor + 1
  !           cell_neighbors(nb_cell) = j

  !           IF (max_neighbor < count_neighbor) THEN
  !             max_neighbor = count_neighbor
  !           END IF
  !         END IF

  !     END DO

  !     offset(i+1) = nb_cell
  !   END DO

  !   ALLOCATE(tmp(nb_cell))
  !   tmp = cell_neighbors(1:nb_cell)
  !   CALL MOVE_ALLOC(tmp, cell_neighbors)

  !   WRITE(*,'(A)') "  -> Writing binary file 1..."
  !   dims1D(1) =  nb_cell
  !   CALL dump_int_array(1, dims1D, cell_neighbors, 'cell_neighbors')

  !   WRITE(*,'(A)') "  -> Writing binary file 2..."
  !   dims1D(1) =  N+1
  !   CALL dump_int_array(1, dims1D, offset, 'offset_cellcells')

  !   WRITE(*,'(A,I10)') "  -> Reallocated cell_neighbors size : ", SIZE(cell_neighbors)
  !   WRITE(*,'(A,I10)') "  -> Max neighbors per cell : ", max_neighbor

  ! END SUBROUTINE compute_cell_neighbors


  SUBROUTINE coloring(grid, cell_neighbors, cell_neighbors_offset, nb_cell, nb_color, cell_color, colored_cells, colored_cells_offset)
  !
  !***********************************************************************
  !
  !     Purpose:  Given a huge amount of cells, apply a graph coloring method
  !               in order to have cells with a certain color. It allows the
  !               GPU version of `ngrad' to perform better.
  !
  !     Params :  
  !
  !     Input:    `N': corresponds to the number of cells, i.e. grid%ncell.
  !               `map': corresponds to the map: cell/nodes, i.e. grid%ielno.
  !               `cell_neighbors': corresponds to the map: cell/cells.
  !               `cell_neighbors_offset(1:N+1)': contains the index information.
  !               `nb_cell': corresponds to the size of the cell_neighbors.
  !   
  !     Output:   `nb_color': The total number of colors.
  !               `cell_color(1:N)': An array corresponding to the map: cell/color.
  !               `color_cell(1:N)': An array corresponding to the map: color/cell.
  !               `colored_cells_offset(1:N+1)': contains the index information.
  !
  !     Local:    `used_color(1:N)': An array that is local to a color. Given cell_i,
  !               contains the colors.
  !               `nb_cc': current number of colored cells.
  !
  !     Notes:    To access the neighbors of cell_i:
  !               [cell_neighbors(cell_neighbors_offset(i)+1), cell_neighbors(cell_neighbors_offset(i+1))]
  !               To access the cells of color_k:
  !               [color_cell(colored_cells_offset(k)+1), cell_neighbors(colored_cells_offset(k+1))]
  !
  !     Authors:  Audic XU
  !
  !     Checked:
  !
  !     Last modified: 13/08/2025
  !
  !***********************************************************************
  !  
    ! In/out variables.
    TYPE(grid_t), INTENT(IN) :: grid
    INTEGER(KIND=4), ALLOCATABLE, INTENT(IN) :: cell_neighbors(:), cell_neighbors_offset(:)
    INTEGER, INTENT(IN) :: nb_cell
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: cell_color(:), colored_cells(:), colored_cells_offset(:)
    INTEGER, INTENT(OUT) :: nb_color
    ! Local variables.
    INTEGER(KIND=4), ALLOCATABLE :: tmp(:)
    INTEGER :: i, j, N
    INTEGER :: map(1:grid%ncell*4)
    LOGICAL :: used_color(1:grid%ncell)
    INTEGER :: dims1D(1), count

    ! Initialisation.
    N = grid%ncell
    nb_color = 1
    map = grid%ielno

    ALLOCATE(cell_color(N))
    cell_color(:) = 0

    WRITE(*,*) ">>> [coloring]"

    DO i = 1, N
      used_color = .FALSE.

      IF (cell_color(i) /= 0) CYCLE

      ! Check neighbors colors
      DO j = cell_neighbors_offset(i) + 1, cell_neighbors_offset(i+1)
        IF (cell_color(cell_neighbors(j)) /= 0) THEN
          used_color(cell_color(cell_neighbors(j))) = .TRUE.
        END IF
      END DO

      ! Find smallest unused color
      DO j = 1, nb_color
        IF (.NOT. used_color(j)) THEN
          cell_color(i) = j
          IF (nb_color < j) nb_color = j
          EXIT
        END IF
      END DO
    END DO

    ! Compute color_cell and offset.
    ALLOCATE(colored_cells(N))
    ALLOCATE(colored_cells_offset(nb_color+1))
    colored_cells(:) = 0
    colored_cells_offset(1) = 0

    DO i = 1, nb_color
      count = 0
      ! Fill cells of color: i.
      DO j = 1, N
        IF (cell_color(j) == i) THEN
          count = count + 1
          colored_cells(count + colored_cells_offset(i)) = j
        END IF
      END DO
      colored_cells_offset(i+1) = colored_cells_offset(i) + count
    END DO

    WRITE(*,'(A)') "  -> Writing binary file..."
    dims1D(1) =  N
    CALL dump_int_array(1, dims1D, cell_color, 'cell_color_reverse_gpu_113')
    dims1D(1) =  N
    CALL dump_int_array(1, dims1D, colored_cells, 'colored_cells_reverse_gpu_113')
    dims1D(1) =  nb_color+1
    CALL dump_int_array(1, dims1D, colored_cells_offset, 'colored_cells_offset_reverse_gpu_113')
  END SUBROUTINE coloring


  SUBROUTINE color_permutation_int(cell_color, colored_cells, colored_cells_offset, array, step)
  !
  !***********************************************************************
  !
  !     Purpose:  Permute contiguous blocks of size `step' in `array' according
  !               according to cell coloring.
  !
  !     Params :  
  !
  !     Input:    `cell_color(1:N)': An array corresponding to the map: cell/color.
  !               `color_cell(1:N)': An array corresponding to the map: color/cell.
  !               `colored_cells_offset(1:N+1)': contains the index information.
  !               `array': The array to be permuted.
  !               `step': Size of each block to be permuted.
  !   
  !     Output:   `array': Array to be permuted in-place.
  !
  !     Local:    `index1' represent the position before permutation
  !               `index2' represent the position after permutation
  !               `tmp' represent a temporary copy of `copy' used during permutation.
  !
  !     Notes:    To access the neighbors of cell_i:
  !               [cell_neighbors(cell_neighbors_offset(i)+1), cell_neighbors(cell_neighbors_offset(i+1))]
  !               To access the cells of color_k:
  !               [color_cell(colored_cells_offset(k)+1), cell_neighbors(colored_cells_offset(k+1))]
  !
  !     Authors:  Audic XU
  !
  !     Checked:
  !
  !     Last modified: 14/08/2025
  !
  !***********************************************************************
  !  
    ! In/out variables.
    INTEGER(KIND=4), ALLOCATABLE, INTENT(IN) :: cell_color(:), colored_cells(:), colored_cells_offset(:)
    INTEGER, ALLOCATABLE, INTENT(INOUT) :: array(:)
    INTEGER, INTENT(IN) :: step
    ! Local variables.
    INTEGER(KIND=4), ALLOCATABLE :: tmp(:)
    INTEGER :: N, i, j, k, l, index1, index2

    ! Initialisation.
    N = SIZE(colored_cells_offset) - 1
    ALLOCATE(tmp(SIZE(array)))
    tmp = array

    DO i = 1, N
      ! Processing color_i.
      DO j = 1, colored_cells_offset(i+1) - colored_cells_offset(i)
        ! Permuting all the cells of color_i.

        ! Find indices for permutation: index1, index2.
        index1 = colored_cells_offset(i) + j
        index2 = colored_cells(index1)

        IF (index1 /= index2) THEN
          DO k = 1, step
            array((index1-1) * step + k) = tmp((index2-1) * step + k)
          END DO

        END IF
      END DO
    END DO

  END SUBROUTINE color_permutation_int


  SUBROUTINE color_permutation_real(cell_color, colored_cells, colored_cells_offset, array, step)
  !
  !***********************************************************************
  !
  !     Purpose:  Given a huge amount of cells, apply a graph coloring method
  !               in order to have cells with a certain color. It allows the
  !               GPU version of `ngrad' to perform better.
  !
  !     Params :  
  !
  !     Input:    `N': corresponds to the number of cells, i.e. grid%ncell.
  !               `map': corresponds to the map: cell/nodes, i.e. grid%ielno.
  !               `cell_neighbors': corresponds to the map: cell/cells.
  !               `cell_neighbors_offset(1:N+1)': contains the index information.
  !               `nb_cell': corresponds to the size of the cell_neighbors.
  !   
  !     Output:   `nb_color': The total number of colors.
  !               `cell_color(1:N)': An array corresponding to the map: cell/color.
  !               `color_cell(1:N)': An array corresponding to the map: color/cell.
  !               `colored_cells_offset(1:N+1)': contains the index information.
  !
  !     Local:    `used_color(1:N)': An array that is local to a color. Given cell_i,
  !               contains the colors.
  !               `nb_cc': current number of colored cells.
  !
  !     Notes:    To access the neighbors of cell_i:
  !               [cell_neighbors(cell_neighbors_offset(i)+1), cell_neighbors(cell_neighbors_offset(i+1))]
  !               To access the cells of color_k:
  !               [color_cell(colored_cells_offset(k)+1), cell_neighbors(colored_cells_offset(k+1))]
  !
  !     Authors:  Audic XU
  !
  !     Checked:
  !
  !     Last modified: 13/08/2025
  !
  !***********************************************************************
  !  
    ! In/out variables.
    INTEGER(KIND=4), ALLOCATABLE, INTENT(IN) :: cell_color(:), colored_cells(:), colored_cells_offset(:)
    REAL(pr), ALLOCATABLE, INTENT(INOUT) :: array(:)
    INTEGER, INTENT(IN) :: step
    ! Local variables.
    REAL(pr), ALLOCATABLE :: tmp(:)
    INTEGER :: N, i, j, k, l, index1, index2, cell1, cell2

    ! Initialisation.
    N = SIZE(colored_cells_offset) - 1
    ALLOCATE(tmp(SIZE(array)))
    tmp = array

    DO i = 1, N
      ! Processing color_i.
      DO j = 1, colored_cells_offset(i+1) - colored_cells_offset(i)
        ! Permuting all the cells of color_i.

        ! Find indices for permutation: index1, index2.
        index1 = colored_cells_offset(i) + j
        index2 = colored_cells(index1)

        IF (index1 /= index2) THEN
          DO k = 1, step
            array((index1-1) * step + k) = tmp((index2-1) * step + k)
          END DO

        END IF
      END DO
    END DO

  END SUBROUTINE color_permutation_real


  SUBROUTINE check_cell_neighbors(grid, cell_neighbors, offset, nb_cell)

    USE mod_grid, only: grid_t
    USE mod_dump
    IMPLICIT NONE

    ! In/out variables.
    TYPE(grid_t), INTENT(IN) :: grid
    INTEGER(KIND=4), ALLOCATABLE, INTENT(IN) :: cell_neighbors(:)
    INTEGER(KIND=4), ALLOCATABLE, INTENT(IN) :: offset(:)
    INTEGER, INTENT(IN) :: nb_cell
    ! Local variables.
    INTEGER :: i, j, k_i, k_j, N
    INTEGER :: map(1:grid%ncell * grid%nvert_max)
    INTEGER, ALLOCATABLE :: map2D(:, :)
    LOGICAL :: cond
    INTEGER :: count_neighbor, max_neighbor
    ! Dump files variables.
    INTEGER :: dims1D(1)
    INTEGER :: unit_tmp
    CHARACTER(LEN=100) :: filename

    ! Initialisation
    N = grid%ncell

    ALLOCATE(map2D(4, N))
    map2D = RESHAPE(grid%ielno, SHAPE(map2D))
    ! map2D = RESHAPE(grid%ielno, SHAPE(map2D))
    map = grid%ielno

    
    PRINT *, "Size of map1D:", SIZE(map)
    PRINT *, "Size of map2D:", SIZE(map2D)

    WRITE(*,*) ">>> [check_cell_neighbors2D]"
    WRITE(*,'(A,I10)') "  -> Number of cells: ", grid%ncell

    PRINT *, "3: ielno(2, 2)", map2D(2, 2)
    PRINT *, "3: ielno(4, 1)", map2D(4, 1)
    PRINT *, ""
    PRINT *, "4: ielno(2, 2)", map(2 + (2-1) * 4)
    PRINT *, "4: ielno(4, 1)", map(4 + (1-1) * 4)
    PRINT *, ""

    PRINT *, "5: ielno(1:20)", map(1:20)


    PRINT *, "cell_neighbors(1:10): ", cell_neighbors(1:10)


    WRITE(*,*) ">>> [check_cell_neighbors: Finished to print]"


  END SUBROUTINE check_cell_neighbors

END MODULE mod_coloring
