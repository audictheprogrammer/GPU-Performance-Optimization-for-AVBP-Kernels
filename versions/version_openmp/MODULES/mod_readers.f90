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

  INTERFACE verif_file
    MODULE PROCEDURE verif_file_2D_REAL, verif_file_3D_REAL
  END INTERFACE verif_file

  INTEGER :: number_error=0
  INTEGER :: number_verification=0
  CHARACTER (len=8) :: donnees_dir
  INTEGER :: taille_donnees_dir
  INTEGER, PARAMETER :: number_max_error=20

CONTAINS 

  SUBROUTINE read_file_1D_INT ( donnees, file_path )

    IMPLICIT NONE

    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    INTEGER, DIMENSION ( : ), ALLOCATABLE, INTENT ( INOUT ) :: donnees
    INTEGER, DIMENSION ( : ), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN ( newunit=uniti, file=file_path, form = "unformatted" )
    READ ( uniti ) ndim
    ALLOCATE ( dims ( ndim ) )
    READ ( uniti ) dims
    ALLOCATE ( donnees ( dims ( 1 ) ) )
    READ ( uniti ) donnees 
    CLOSE ( uniti )
    DEALLOCATE ( dims )

  END SUBROUTINE read_file_1D_INT

  SUBROUTINE read_file_2D_INT ( donnees, file_path )

    IMPLICIT NONE

    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    INTEGER, DIMENSION ( :, : ), ALLOCATABLE, INTENT ( INOUT ) :: donnees
    INTEGER, DIMENSION ( : ), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN ( newunit=uniti, file=file_path, form = "unformatted" )
    READ ( uniti ) ndim
    ALLOCATE ( dims ( ndim ) )
    READ ( uniti ) dims
    ALLOCATE ( donnees ( dims ( 1 ), dims ( 2 ) ) )
    READ ( uniti ) donnees 
    CLOSE ( uniti )
    DEALLOCATE ( dims )

  END SUBROUTINE read_file_2D_INT

  SUBROUTINE read_file_1D_REAL ( donnees, file_path )

    IMPLICIT NONE

    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    REAL(pr), DIMENSION ( : ), ALLOCATABLE, INTENT ( INOUT ) :: donnees
    INTEGER, DIMENSION ( : ), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN ( newunit=uniti, file=file_path, form = "unformatted" )
    READ ( uniti ) ndim
    ALLOCATE ( dims ( ndim ) )
    READ ( uniti ) dims
    ALLOCATE ( donnees ( dims ( 1 ) ) )
    READ ( uniti ) donnees 
    CLOSE ( uniti )
    DEALLOCATE ( dims )

  END SUBROUTINE read_file_1D_REAL

  SUBROUTINE read_file_2D_REAL ( donnees, file_path )

    IMPLICIT NONE

    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    REAL(pr), DIMENSION ( :, : ), ALLOCATABLE, INTENT ( INOUT ) :: donnees
    INTEGER, DIMENSION ( : ), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN ( newunit=uniti, file=file_path, form = "unformatted" )
    READ ( uniti ) ndim
    ALLOCATE ( dims ( ndim ) )
    READ ( uniti ) dims
    ALLOCATE ( donnees ( dims ( 1 ), dims ( 2 ) ) )
    READ ( uniti ) donnees
    CLOSE ( uniti )
    DEALLOCATE ( dims )

  END SUBROUTINE read_file_2D_REAL

  SUBROUTINE read_file_3D_REAL ( donnees, file_path )

    IMPLICIT NONE

    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    REAL(pr), DIMENSION ( :, :, : ), ALLOCATABLE, INTENT ( INOUT ) :: donnees
    INTEGER, DIMENSION ( : ), ALLOCATABLE :: dims
    INTEGER :: uniti, ndim, i

    OPEN ( newunit=uniti, file=file_path, form = "unformatted" )
    READ ( uniti ) ndim
    ALLOCATE ( dims ( ndim ) )
    READ ( uniti ) dims
    ALLOCATE ( donnees ( dims ( 1 ), dims ( 2 ), dims ( 3 ) ) )
    READ ( uniti ) donnees 
    CLOSE ( uniti )
    DEALLOCATE ( dims )
  END SUBROUTINE read_file_3D_REAL

  FUNCTION read_grid()
    IMPLICIT NONE

    TYPE( grid_t ) :: read_grid
    INTEGER :: erreur, uniti
    CHARACTER ( len=strl ) :: junk, file_path

    OPEN ( newunit=uniti, file="../../donnees/"//donnees_dir(:taille_donnees_dir)//"grid.txt", iostat=erreur )
    IF ( erreur == 0 ) THEN
      READ ( uniti, * ) junk, read_grid%ndim
      READ ( uniti, * ) junk, read_grid%neq
      READ ( uniti, * ) junk, read_grid%neqs
      READ ( uniti, * ) junk, read_grid%neqfic
      READ ( uniti, * ) junk, read_grid%neq_tpf
      READ ( uniti, * ) junk, read_grid%ngroup
      READ ( uniti, * ) junk, read_grid%nnode
      READ ( uniti, * ) junk, read_grid%ncell
      READ ( uniti, * ) junk, read_grid%ntvert
      READ ( uniti, * ) junk, read_grid%ntvertd
      READ ( uniti, * ) junk, read_grid%nvert_max
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"ngbegin.int"
      CALL read_file( read_grid%ngbegin, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"temperature.real"
      CALL read_file( read_grid%data_n%temperature, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_temperature.real"
      CALL read_file( read_grid%data_n%grad_temperature, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"pressure.real"
      CALL read_file( read_grid%data_n%pressure, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_pressure.real"
      CALL read_file( read_grid%data_n%grad_pressure, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"w.real"
      CALL read_file( read_grid%data_n%w, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w.real"
      CALL read_file( read_grid%data_n%grad_w, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"w_spec.real"
      CALL read_file( read_grid%data_n%w_spec, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec.real"
      CALL read_file( read_grid%data_n%grad_w_spec, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"ielno.int"
      CALL read_file ( read_grid%ielno, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"nglength.int"
      CALL read_file ( read_grid%nglength, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"snc.real"
      CALL read_file ( read_grid%bnd%snc, file_path )
      file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"volninv.real"
      CALL read_file ( read_grid%data_n%volninv, file_path )
    ELSE
      PRINT *, "Problème ouverture ", erreur
    END IF
    CLOSE ( uniti )
  END FUNCTION read_grid

  SUBROUTINE read_file_txt_2D_INT ( donnees, file_path )
    IMPLICIT NONE
    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    INTEGER, DIMENSION ( :, : ), INTENT ( IN ) :: donnees

    INTEGER :: uniti, x, y, true_val, erreur
    CHARACTER ( len = strl ) :: ll

    erreur = 0
    OPEN ( newunit=uniti, file=file_path )
    READ ( uniti, iostat=erreur,fmt= * ) x, y, true_val
    DO WHILE ( erreur == 0 )
      PRINT*, "val récupéré =", donnees ( x, y )
      PRINT*, "true val     =", true_val
      READ ( uniti, iostat=erreur,fmt= * ) x, y, true_val
    END DO
    CLOSE ( uniti )
  END SUBROUTINE read_file_txt_2D_INT

  SUBROUTINE read_file_txt_2D_REAL ( donnees, file_path )
    IMPLICIT NONE
    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    REAL(pr), DIMENSION ( :, : ), INTENT ( IN ) :: donnees

    REAL(pr) :: true_val
    INTEGER :: uniti, x, y, erreur

    erreur=0
    OPEN ( newunit=uniti, file=file_path )
    READ ( uniti, iostat=erreur,fmt= * ) x, y, true_val
    DO WHILE ( erreur == 0 )
      PRINT*, "val récupéré =", donnees ( x, y )
      PRINT*, "true val     =", true_val
      READ ( uniti, iostat=erreur,fmt= * ) x, y, true_val
    END DO
    CLOSE ( uniti )
  END SUBROUTINE read_file_txt_2D_REAL

  SUBROUTINE read_file_txt_3D_REAL ( donnees, file_path )
    IMPLICIT NONE
    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    REAL(pr), DIMENSION ( :, :, : ), INTENT ( IN ) :: donnees

    REAL(pr) :: true_val
    INTEGER :: uniti, x, y, z, erreur

    erreur=0
    OPEN ( newunit=uniti, file=file_path )
    READ ( uniti, iostat=erreur,fmt= * ) x, y, z, true_val
    DO WHILE ( erreur == 0 )
      PRINT*, "val récupéré =", donnees ( x, y, z )
      PRINT*, "true val     =", true_val
      READ ( uniti, iostat=erreur,fmt= * ) x, y, z, true_val
    END DO
    CLOSE ( uniti )
  END SUBROUTINE read_file_txt_3D_REAL

  SUBROUTINE verif_grid ( grid )
    IMPLICIT NONE
    TYPE( grid_t ) :: grid
    CHARACTER ( len=strl ) :: file_path

    ! Verif pour grad_w.real

    PRINT*, "Vérification de grad_w"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w.real.txt"
    CALL read_file_txt( grid%data_n%grad_w, file_path )

    ! Verif pour grad_w_spec.real

    PRINT*, "Vérification de grad_w_spec"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec.real.txt"
    CALL read_file_txt( grid%data_n%grad_w_spec, file_path )

    ! Verif pour ngbegin.int

    PRINT*, "Vérification de ngbegin"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"ngbegin.int.txt"
    CALL read_file_txt( grid%ngbegin, file_path )

    ! Verif pour w.real

    PRINT*, "Vérification de w"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"w.real.txt"
    CALL read_file_txt( grid%data_n%w, file_path )

    ! Verif pour w_spec.real

    PRINT*, "Vérification de w_spec"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"w_spec.real.txt"
    CALL read_file_txt( grid%data_n%w_spec, file_path )

  END SUBROUTINE verif_grid


  SUBROUTINE verif_file_for_after ()
    IMPLICIT NONE
    CHARACTER ( len = strl )                      :: file_path
    REAL(pr), DIMENSION ( :, :, : ), ALLOCATABLE :: donnees

    PRINT*, "Vérification grad_w_after_cons_tens"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_after_cons_tens.real"
    CALL read_file ( donnees, file_path )
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_after_cons_tens.real.txt"
    CALL read_file_txt ( donnees, file_path )
    DEALLOCATE ( donnees )
    
    PRINT*, "Vérification grad_w_after_ngrad"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_after_ngrad.real"
    CALL read_file ( donnees, file_path )
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_after_ngrad.real.txt"
    CALL read_file_txt ( donnees, file_path )
    DEALLOCATE ( donnees )

    PRINT*, "Vérification grad_w_spec_after_cons_tens"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec_after_cons_tens.real"
    CALL read_file ( donnees, file_path )
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec_after_cons_tens.real.txt"
    CALL read_file_txt ( donnees, file_path )
    DEALLOCATE ( donnees )

    PRINT*, "Vérification grad_w_spec_after_ngrad"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec_after_ngrad.real"
    CALL read_file ( donnees, file_path )
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec_after_ngrad.real.txt"
    CALL read_file_txt ( donnees, file_path )
    DEALLOCATE ( donnees )
    

  END SUBROUTINE verif_file_for_after

  SUBROUTINE verif_file_2D_REAL ( donnees, file_path, file_verif_name, erreur_autorisee )
    IMPLICIT NONE
    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    CHARACTER ( len = strl ), INTENT ( IN ) :: file_verif_name
    REAL(pr), DIMENSION ( :, : ), INTENT ( IN ) :: donnees
    REAL(pr), INTENT (IN) :: erreur_autorisee

    REAL(pr), DIMENSION ( :, : ), ALLOCATABLE :: donnees_to_correspond
    REAL(pr) :: true_val
    INTEGER :: x, y, erreur, nbr_previous_err
    INTEGER, DIMENSION(2) :: taille_donnees, taille_donnees_to_correspond

    nbr_previous_err = number_error

    CALL read_file( donnees_to_correspond, file_path )
    
    taille_donnees=shape(donnees)
    taille_donnees_to_correspond=shape(donnees_to_correspond)
    IF ( taille_donnees(1)==taille_donnees_to_correspond(1) .AND. &
         taille_donnees(2)==taille_donnees_to_correspond(2)) THEN
      DO x=1,taille_donnees(1)
        DO y=1,taille_donnees(2)
          number_verification=number_verification+1
          IF ( ieee_is_nan ( donnees ( x,y ) ) ) THEN
            IF (number_error == nbr_previous_err) THEN
              PRINT*, file_verif_name
            END IF
            number_error=number_error+1
            PRINT*, "Erreur", number_error, " : Donnée calculée", x, y, "est NaN"
          ELSE IF ( ieee_is_nan ( donnees_to_correspond ( x,y ) ) ) THEN
            IF (number_error == nbr_previous_err) THEN
              PRINT*, file_verif_name
            END IF
            number_error=number_error+1
            PRINT*, "Erreur", number_error, " : Donnée récupéré", x, y, "est NaN"
          ELSE
            IF ( ABS ( donnees_to_correspond ( x,y ) - donnees ( x,y ) ) / ABS ( donnees_to_correspond ( x,y ) ) > percent ) THEN
              IF ( ABS ( donnees_to_correspond ( x,y ) ) > erreur_autorisee ) THEN
                IF (number_error == nbr_previous_err) THEN
                  PRINT*, file_verif_name
                END IF
                number_error=number_error+1
                IF (number_error-nbr_previous_err < number_max_error) THEN
                  PRINT*, "Erreur", number_error, " : Trop grand écart pour ", x, y, " entre", donnees_to_correspond ( x,y ), "et", donnees ( x,y )
                END IF
              END IF
            END IF
          END IF
        END DO
      END DO
    ELSE
      number_error=number_error+1
      PRINT*, "Erreur", number_error, " : Différences de dimensions :: calc : ", taille_donnees,&
              " / orig : ", taille_donnees_to_correspond
    END IF
    DEALLOCATE ( donnees_to_correspond )

  END SUBROUTINE verif_file_2D_REAL

  SUBROUTINE verif_file_3D_REAL ( donnees, file_path, file_verif_name, erreur_autorisee )
    IMPLICIT NONE
    CHARACTER ( len = strl ), INTENT ( IN ) :: file_path
    CHARACTER ( len = strl ), INTENT ( IN ) :: file_verif_name
    REAL(pr), DIMENSION ( :, :, : ), INTENT ( IN ) :: donnees
    REAL(pr), INTENT (IN) :: erreur_autorisee

    REAL(pr), DIMENSION ( :, :, : ), ALLOCATABLE :: donnees_to_correspond
    REAL(pr) :: true_val
    INTEGER :: x, y, z, erreur, nbr_previous_err
    INTEGER, DIMENSION(3) :: taille_donnees, taille_donnees_to_correspond

    nbr_previous_err = number_error

    CALL read_file( donnees_to_correspond, file_path )
    
    taille_donnees=shape(donnees)
    taille_donnees_to_correspond=shape(donnees_to_correspond)
    IF ( taille_donnees(1)==taille_donnees_to_correspond(1) .AND. &
         taille_donnees(2)==taille_donnees_to_correspond(2) .AND. &
         taille_donnees(3)==taille_donnees_to_correspond(3) ) THEN
      DO x=1,taille_donnees(1)
        DO y=1,taille_donnees(2)
          DO z=1,taille_donnees(3)
           number_verification=number_verification+1
            IF ( ieee_is_nan ( donnees ( x,y,z ) ) ) THEN
              IF (number_error == nbr_previous_err) THEN
                PRINT*, file_verif_name
              END IF
              number_error=number_error+1
              PRINT*, "Erreur", number_error, " : Donnée calculée", x, y, z, "est NaN"
            ELSE IF ( ieee_is_nan ( donnees_to_correspond ( x,y,z ) ) ) THEN
              IF (number_error == nbr_previous_err) THEN
                PRINT*, file_verif_name
              END IF
              number_error=number_error+1
              PRINT*, "Erreur", number_error, " : Donnée récupéré", x, y, z, "est NaN"
            ELSE
              IF ( ABS ( donnees_to_correspond ( x,y,z ) - donnees ( x,y,z ) ) / ABS ( donnees_to_correspond ( x,y,z ) ) > percent ) THEN
                IF ( ABS ( donnees_to_correspond ( x,y,z ) ) > erreur_autorisee ) THEN
                  IF (number_error == nbr_previous_err) THEN
                    PRINT*, file_verif_name
                  END IF
                  number_error=number_error+1
                  IF (number_error-nbr_previous_err < number_max_error) THEN
                    PRINT*, "Erreur", number_error, " : Trop grand écart pour ", x, y, z, " entre", donnees_to_correspond ( x,y,z ), "et", donnees ( x,y,z )
                  END IF
                END IF
              END IF
            END IF
          END DO
        END DO
      END DO
    ELSE
      number_error=number_error+1
      IF (number_error == nbr_previous_err) THEN
        PRINT*, file_verif_name
      END IF
      PRINT*, "Erreur", number_error, " : Différences de dimensions :: calc : ", taille_donnees,&
              " / orig : ", taille_donnees_to_correspond
    END IF
    DEALLOCATE ( donnees_to_correspond )
  END SUBROUTINE verif_file_3D_REAL

  SUBROUTINE verif_grid_after_ngrad ( grid )
    IMPLICIT NONE
    TYPE( grid_t ) :: grid
    CHARACTER ( len=strl ) :: file_path
    CHARACTER ( len = strl ) :: file_verif_name

    ! Verif pour grad_pressure_after_ngrad.real

    file_verif_name = "Vérification de grad_pressure_after_ngrad"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_pressure_after_ngrad.real"
    CALL verif_file( grid%data_n%grad_pressure, file_path, file_verif_name, eps20 )

    ! Verif pour grad_temperature_after_ngrad.real
    file_verif_name = "Vérification de grad_temperature_after_ngrad"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_temperature_after_ngrad.real"
    CALL verif_file( grid%data_n%grad_temperature, file_path, file_verif_name, eps20 )

    ! Verif pour grad_w_after_ngrad.real
    file_verif_name = "Vérification de grad_w_after_ngrad"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_after_ngrad.real"
    CALL verif_file( grid%data_n%grad_w, file_path, file_verif_name, eps20 )

    ! Verif pour grad_w_spec_after_ngrad.real
    file_verif_name = "Vérification de grad_w_spec_after_ngrad"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec_after_ngrad.real"
    CALL verif_file( grid%data_n%grad_w_spec, file_path, file_verif_name, eps20 )

  END SUBROUTINE verif_grid_after_ngrad

  SUBROUTINE verif_grid_after_cons_tens ( grid )
    IMPLICIT NONE
    TYPE( grid_t ) :: grid
    CHARACTER ( len=strl ) :: file_path
    CHARACTER ( len = strl ) :: file_verif_name

    ! Verif pour grad_pressure_after_cons_tens.real
    file_verif_name = "Vérification de grad_pressure_after_cons_tens"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_pressure_after_cons_tens.real"
    CALL verif_file( grid%data_n%grad_pressure, file_path, file_verif_name, eps13 )

    ! Verif pour grad_temperature_after_cons_tens.real
    file_verif_name = "Vérification de grad_temperature_after_cons_tens"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_temperature_after_cons_tens.real"
    CALL verif_file( grid%data_n%grad_temperature, file_path, file_verif_name, eps13 )

    ! Verif pour grad_w_after_cons_tens.real
    file_verif_name = "Vérification de grad_w_after_cons_tens"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_after_cons_tens.real"
    CALL verif_file( grid%data_n%grad_w, file_path, file_verif_name, eps13 )

    ! Verif pour grad_w_spec_after_cons_tens.real
    file_verif_name = "Vérification de grad_w_spec_after_cons_tens"
    file_path = "../../donnees/"//donnees_dir(:taille_donnees_dir)//"grad_w_spec_after_cons_tens.real"
    CALL verif_file( grid%data_n%grad_w_spec, file_path, file_verif_name, eps13 )

  END SUBROUTINE verif_grid_after_cons_tens

END MODULE mod_readers
