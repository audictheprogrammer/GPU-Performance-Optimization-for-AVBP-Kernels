!     ===============================================================
!     Copyright (c) CERFACS (all rights reserved)
!     ===============================================================
MODULE mod_compute_cell_cells

  USE mod_grid, ONLY: grid_t
  USE mod_dump
  IMPLICIT NONE
  
CONTAINS

  SUBROUTINE compute_cell_cells (grid, cell_cells, offset, nb_cell)
  !
  !***********************************************************************
  !
  !     Purpose:  Given a map cell/nodes, constructs the cell/cells.
  !
  !     Params :  
  !
  !     Input:    `grid' corresponds to the entire grid.
  !               `grid%ielno' corresponds to the map: cell/nodes.
  !   
  !     Output:   `cell_cells(:)' corresponds to the map: cell/cells. 
  !               `offset(:)' contains the index information.
  !               `nb_cell' corresponds to the size of the cell_cells.
  !
  !     Local:
  !
  !     Notes:    To access the neighbors of cell_i:
  !               [cell_cells(offset(i)+1), cell_cells(offset(i+1))]
  !
  !     Authors:  Audic XU
  !
  !     Checked:
  !
  !     Last modified: 01/08/2025
  !
  !***********************************************************************
  !
    USE mod_grid, only: grid_t
    USE mod_dump
    IMPLICIT NONE

    ! In/out variables.
    TYPE(grid_t), INTENT(IN) :: grid
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: cell_cells(:)
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: offset(:)
    INTEGER, INTENT(OUT) :: nb_cell
    ! Local variables.
    INTEGER(KIND=4), ALLOCATABLE :: tmp(:)
    INTEGER :: i, j, k_i, k_j, N
    INTEGER :: map(1:grid%ncell * 4)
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

    ALLOCATE(cell_cells(N * 100))
    ALLOCATE(offset(N + 1))
    cell_cells(:) = 0
    offset(:) = 0

    WRITE(*,*) ">>> [compute_cell_cells]"
    WRITE(*,'(A,I10)') "  -> Number of cells           : ", grid%ncell
    WRITE(*,'(A,I10)') "  -> Allocated cell_cells size : ", SIZE(cell_cells)
    WRITE(*,'(A,I10)') "  -> Allocated offset size     : ", SIZE(offset)

    DO i = 1, N
      count_neighbor = 0
      DO j = 1, N
          IF (j == i) THEN
            CYCLE
          END IF
          cond = .TRUE.
          ! cell_i and cell_j share nodes?
          DO k_i = 1, 4
              DO k_j = 1, 4
                  IF (map(i + (k_i - 1) * N) == map(j + (k_j - 1) * N)) THEN
                      cond = .FALSE.
                  END IF
              END DO
          END DO

          IF (cond == .FALSE.) THEN
            nb_cell = nb_cell + 1
            count_neighbor = count_neighbor + 1
            cell_cells(nb_cell) = j

            IF (max_neighbor < count_neighbor) THEN
              max_neighbor = count_neighbor
            END IF
          END IF

      END DO

      offset(i+1) = nb_cell
    END DO

    ALLOCATE(tmp(nb_cell))
    tmp = cell_cells(1:nb_cell)
    CALL MOVE_ALLOC(tmp, cell_cells)

    WRITE(*,'(A)') "  -> Writing binary file 1..."
    dims1D(1) =  nb_cell
    CALL dump_int_array(1, dims1D, cell_cells, 'cell_cells')

    WRITE(*,'(A)') "  -> Writing binary file 2..."
    dims1D(1) =  N+1
    CALL dump_int_array(1, dims1D, offset, 'offset_cellcells')

    WRITE(*,'(A,I10)') "  -> Reallocated cell_cells size : ", SIZE(cell_cells)
    WRITE(*,'(A,I10)') "  -> Max neighbors per cell : ", max_neighbor

  END SUBROUTINE compute_cell_cells


  SUBROUTINE coloring(grid, cell_cells, offset, nb_cell, nb_color, cell_color)
  !
  !***********************************************************************
  !
  !     Purpose:  Given a huge amount of cells, apply a graph coloring method
  !               in order to have cells with a certain color. It allows the
  !               GPU version of `ngrad' to perform better.
  !
  !     Params :  
  !
  !     Input:    `N' corresponds to the number of cells, i.e. grid%ncell.
  !               `map' corresponds to the map: cell/nodes, i.e. grid%ielno.
  !               `cell_cells' corresponds to the map: cell/cells.
  !               `offset(:)' contains the index information.
  !               `nb_cell' corresponds to the size of the cell_cells.
  !   
  !     Output:   `nb_color': The total number of colors.
  !               `cell_color(1:N)': An array corresponding to the map: cell/color.

  !     Local:    `used_color(1:N)': An array that is local to a color. Given cell_i,
  !               contains the colors.
  !               `nb_cc' current number of colored cells.
  !
  !     Notes:    To access the neighbors of cell_i:
  !               [cell_cells(offset(i)+1), cell_cells(offset(i+1))]
  !
  !     Authors:  Audic XU
  !
  !     Checked:
  !
  !     Last modified: 01/08/2025
  !
  !***********************************************************************
  !  
    ! In/out variables.
    TYPE(grid_t), INTENT(IN) :: grid
    INTEGER(KIND=4), ALLOCATABLE, INTENT(IN) :: cell_cells(:), offset(:)
    INTEGER, INTENT(IN) :: nb_cell
    INTEGER(KIND=4), ALLOCATABLE, INTENT(OUT) :: cell_color(:)
    INTEGER, INTENT(OUT) :: nb_color
    ! Local variables.
    INTEGER(KIND=4), ALLOCATABLE :: tmp(:)
    INTEGER :: i, j, N
    INTEGER :: map(1:grid%ncell*4)
    LOGICAL :: used_color(1:grid%ncell)
    INTEGER :: dims1D(1)

    ! Initialisation.
    N = grid%ncell
    nb_color = 0
    map = grid%ielno

    ALLOCATE(cell_color(grid%ncell))
    cell_color(:) = 0

    WRITE(*,*) ">>> [coloring]"

    DO i = 1, N
      used_color = .FALSE.

      IF (cell_color(i) /= 0) CYCLE

      ! Check neighbors colors
      DO j = offset(i) + 1, offset(i+1)
        IF (cell_color(cell_cells(j)) /= 0) THEN
          used_color(cell_color(cell_cells(j))) = .TRUE.
        END IF
      END DO

      ! Find smallest unused color
      DO j = 1, N
        IF (.NOT. used_color(j)) THEN
          cell_color(i) = j
          IF (nb_color < j) nb_color = j
          EXIT
        END IF
      END DO
    END DO

    DEALLOCATE(cell_cells, offset)

    WRITE(*,'(A)') "  -> Writing binary file..."
    dims1D(1) =  N
    CALL dump_int_array(1, dims1D, cell_color, 'cell_color')

  END SUBROUTINE coloring

END MODULE mod_compute_cell_cells
