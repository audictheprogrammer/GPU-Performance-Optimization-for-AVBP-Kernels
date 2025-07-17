SUBROUTINE initialisation_test ( n_test )

  USE mod_param_defs
  USE mod_readers,          ONLY: donnees_dir,taille_donnees_dir
  USE mod_input_param_defs, ONLY : tgath,tgrad,tscal,tscat,vl_gath,vl_grad,vl_scal,vl_scat,nw_gath,nw_grad,nw_scal,nw_scat

  IMPLICIT NONE

  INTEGER, INTENT ( IN ) :: n_test
    
  write(6,'(1A12, 1I2)') "TEST NUMERO ", n_test

  SELECT CASE (n_test)
  CASE ( 1 )
    ! échauffement
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE ( 2 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE ( 3 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 2
    nw_grad = 2
    nw_scal = 2
    nw_scat = 2
  CASE ( 4 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 4
    nw_grad = 4
    nw_scal = 4
    nw_scat = 4
  CASE ( 5 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 8
    nw_grad = 8
    nw_scal = 8
    nw_scat = 8
  CASE ( 6 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 16
    nw_grad = 16
    nw_scal = 16
    nw_scat = 16
  CASE ( 7 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 32
    nw_grad = 32
    nw_scal = 32
    nw_scat = 32
  CASE ( 8 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 64
    vl_grad = 64
    vl_scal = 64
    vl_scat = 64
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE ( 9 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 64
    vl_grad = 64
    vl_scal = 64
    vl_scat = 64
    nw_gath = 2
    nw_grad = 2
    nw_scal = 2
    nw_scat = 2
  CASE ( 10 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 64
    vl_grad = 64
    vl_scal = 64
    vl_scat = 64
    nw_gath = 4
    nw_grad = 4
    nw_scal = 4
    nw_scat = 4
  CASE ( 11 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 64
    vl_grad = 64
    vl_scal = 64
    vl_scat = 64
    nw_gath = 8
    nw_grad = 8
    nw_scal = 8
    nw_scat = 8
  CASE ( 12 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 64
    vl_grad = 64
    vl_scal = 64
    vl_scat = 64
    nw_gath = 16
    nw_grad = 16
    nw_scal = 16
    nw_scat = 16
  CASE ( 13 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 128
    vl_grad = 128
    vl_scal = 128
    vl_scat = 128
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE ( 14 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 128
    vl_grad = 128
    vl_scal = 128
    vl_scat = 128
    nw_gath = 2
    nw_grad = 2
    nw_scal = 2
    nw_scat = 2
  CASE ( 15 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 128
    vl_grad = 128
    vl_scal = 128
    vl_scat = 128
    nw_gath = 4
    nw_grad = 4
    nw_scal = 4
    nw_scat = 4
  CASE ( 16 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 128
    vl_grad = 128
    vl_scal = 128
    vl_scat = 128
    nw_gath = 8
    nw_grad = 8
    nw_scal = 8
    nw_scat = 8
  CASE ( 17 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 256
    vl_grad = 256
    vl_scal = 256
    vl_scat = 256
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE ( 18 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 256
    vl_grad = 256
    vl_scal = 256
    vl_scat = 256
    nw_gath = 2
    nw_grad = 2
    nw_scal = 2
    nw_scat = 2
  CASE ( 19 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 256
    vl_grad = 256
    vl_scal = 256
    vl_scat = 256
    nw_gath = 4
    nw_grad = 4
    nw_scal = 4
    nw_scat = 4
  CASE ( 20 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 512
    vl_grad = 512
    vl_scal = 512
    vl_scat = 512
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE ( 21 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 512
    vl_grad = 512
    vl_scal = 512
    vl_scat = 512
    nw_gath = 2
    nw_grad = 2
    nw_scal = 2
    nw_scat = 2
  CASE ( 22 )
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 1024
    vl_grad = 1024
    vl_scal = 1024
    vl_scat = 1024
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE ( 55 )
    donnees_dir = "32/     "
    taille_donnees_dir = 3
    vl_gath = 32
    vl_grad = 32
    vl_scal = 32
    vl_scat = 32
    nw_gath = 1
    nw_grad = 1
    nw_scal = 1
    nw_scat = 1
  CASE DEFAULT
    donnees_dir = "1000000/"
    taille_donnees_dir = 8
    vl_gath = 32
    vl_grad = 64
    vl_scal = 1024
    vl_scat = 32
    nw_gath = 8
    nw_grad = 1
    nw_scal = 1
    nw_scat = 2
  END SELECT

  tgath = zerod
  tgrad = zerod
  tscal = zerod
  tscat = zerod


END SUBROUTINE initialisation_test
