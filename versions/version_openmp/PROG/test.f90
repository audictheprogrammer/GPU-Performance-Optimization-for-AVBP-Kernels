PROGRAM test
 
  USE mod_param_defs
  USE mod_input_param_defs, ONLY : tgath, tgrad, tscal, tscat
  USE mod_readers, ONLY: verif_grid, verif_file_for_after, verif_grid_after_ngrad, verif_grid_after_cons_tens
  USE mod_grid, ONLY: grid_t
  USE mod_ngrad, ONLY: ngrad
  USE mod_save_values, ONLY: save_values
  !USE MPI, ONLY : MPI_WTIME
  USE omp_lib
 
  IMPLICIT NONE
 
  TYPE ( grid_t ) :: grid
  INTEGER :: kgroup,nvert,ng1,ng2,ng3,nglen
  DOUBLE PRECISION :: t1,t2,t3,t4,t5,t6,t7,t8,t9,t10,t1prec,t2prec,t3prec,t4prec,t5prec,t6prec
  DOUBLE PRECISION :: t7prec,t8prec,t9prec,t10prec,tgathprec,tgradprec,tscalprec,tscatprec
  INTEGER, PARAMETER :: nbr_tests=24, nbr_repet=1000
  INTEGER :: n_test, uniti, n_repet
  CHARACTER (len = 256) :: type_test

  !$OMP REQUIRES unified_shared_memory
  
  ! 55 pour le cas test avec 32
  DO n_test=23, nbr_tests

    CALL initialisation_test ( n_test )

    t1=zerod
    t2=zerod
    t3=zerod
    t4=zerod
    t5=zerod
    t6=zerod
    t7=zerod
    t8=zerod
    t9=zerod
    t10=zerod

    CALL initialisation ( grid )

    DO n_repet=1, nbr_repet
    
      
      
    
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

      ! CALL verif_grid ( grid )
      ! CALL verif_file_for_after
      
      t1 = omp_get_wtime() 
      

      
      DO kgroup=1,grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1,kgroup)
        ng2   = grid%ngbegin(2,kgroup)
        ng3   = grid%ngbegin(3,kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad ( grid,grid%neq,nvert,nglen,grid%ielno(ng2),grid%bnd%snc(ng3),grid%data_n%w,grid%data_n%grad_w )
      END DO

      t2 = omp_get_wtime() 
      t2 = t2 + t2prec - t1prec
      t3 = omp_get_wtime() 
      
      DO kgroup=1,grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1,kgroup)
        ng2   = grid%ngbegin(2,kgroup)
        ng3   = grid%ngbegin(3,kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad ( grid,grid%neqs,nvert,nglen,grid%ielno(ng2),grid%bnd%snc(ng3),grid%data_n%w_spec,grid%data_n%grad_w_spec )
      END DO

      t4 = omp_get_wtime() 
      t4 = t4 + t4prec - t3prec
      t5 = omp_get_wtime() 

      DO kgroup=1,grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1,kgroup)
        ng2   = grid%ngbegin(2,kgroup)
        ng3   = grid%ngbegin(3,kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad ( grid,1,nvert,nglen,grid%ielno(ng2),grid%bnd%snc(ng3),grid%data_n%pressure,grid%data_n%grad_pressure )
      END DO

      t6 = omp_get_wtime() 
      t6 = t6 + t6prec - t5prec
      t7 = omp_get_wtime() 

      DO kgroup=1,grid%ngroup
        nvert = grid%nvert_max
        ng1   = grid%ngbegin(1,kgroup)
        ng2   = grid%ngbegin(2,kgroup)
        ng3   = grid%ngbegin(3,kgroup)
        nglen = grid%nglength(kgroup)
        CALL ngrad ( grid,1,nvert,nglen,grid%ielno(ng2),grid%bnd%snc(ng3),grid%data_n%temperature,grid%data_n%grad_temperature )
      END DO

      t8 = omp_get_wtime() 
      t8 = t8 + t8prec - t7prec   
    
      !$omp target update from(grid%data_n%grad_w,grid%data_n%grad_w_spec,grid%data_n%grad_pressure,grid%data_n%grad_temperature)

      ! CALL verif_grid_after_ngrad ( grid )

      t9 = omp_get_wtime() 

    ! CALL wall_impermeable ( grid%data_n,grid%data_bnd_n,grid%bnd )

      CALL cons_tens ( grid%nnode,grid%neq,grid%ndim,grid%data_n%volninv,grid%data_n%grad_w,grid%data_n%grad_w )
      CALL cons_tens ( grid%nnode,1,grid%ndim,grid%data_n%volninv,grid%data_n%grad_pressure,grid%data_n%grad_pressure )
      CALL cons_tens ( grid%nnode,1,grid%ndim,grid%data_n%volninv,grid%data_n%grad_temperature,grid%data_n%grad_temperature )
      CALL cons_tens ( grid%nnode,grid%neqs,grid%ndim,grid%data_n%volninv,grid%data_n%grad_w_spec,grid%data_n%grad_w_spec )

      t10 = omp_get_wtime() 
      t10 = t10 + t10prec - t9prec 
    
      !$omp target update from(grid%data_n%grad_w,grid%data_n%grad_w_spec,grid%data_n%grad_pressure,grid%data_n%grad_temperature)

       !CALL verif_grid_after_cons_tens ( grid )

      IF ( MODULO ( 10 * (n_repet - 1) , nbr_repet ) == 0 ) THEN
        WRITE (6, *) "    "
        WRITE (6, *) "============================================================="
        WRITE (6, *) "    "
        WRITE (6, *) "Nombre de répétition du même test (temps sommés) :", n_repet 

        WRITE (6, *) "Temps ngrad", t8-t7 + t6-t5 + t4-t3 + t2-t1 - t8prec + t7prec - t6prec + t5prec - t4prec + t3prec - t2prec + t1prec
        WRITE (6, '(1A21, 1D)') "   pour w.          : ", t2-t1 - t2prec + t1prec
        WRITE (6, '(1A21, 1D)') "   pour w_spec.     : ", t4-t3 - t4prec + t3prec
        WRITE (6, '(1A21, 1D)') "   pour pressure    : ", t6-t5 - t6prec + t5prec
        WRITE (6, '(1A21, 1D)') "   pour temperature : ", t8-t7 - t8prec + t7prec
        WRITE (6, '(1A21, 1D)') "Temps total yo    : ", tscalprec
        WRITE (6, '(1A21, 1D)') "Temps total mec    : ", tscal
        WRITE (6, '(1A21, 1D)') "Temps total gather  : ", tgath - tgathprec
        WRITE (6, '(1A21, 1D)') "Temps total grad    : ", tgrad - tgradprec
        WRITE (6, '(1A21, 1D)') "Temps total scale   : ", tscal - tscalprec
        WRITE (6, '(1A21, 1D)') "Temps total scatter : ", tscat - tscatprec
        WRITE (6, *) "Temps cons_tens", t10-t9 - t10prec + t9prec
        WRITE (6, *) "Temps total", t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1 - t10prec + t9prec - t8prec + t7prec - t6prec + t5prec - t4prec + t3prec - t2prec + t1prec
        WRITE (6, *) "    "
        WRITE (6, *) "============================================================="
        WRITE (6, *) "    "
      END IF

    
    
    END DO
    
    CALL finalisation ( grid )
    
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "Nombre de répétition du même test (temps sommés) :", nbr_repet 

    WRITE (6, *) "Temps ngrad", t8-t7 + t6-t5 + t4-t3 + t2-t1
    WRITE (6, '(1A21, 1D)') "   pour w.          : ", t2-t1
    WRITE (6, '(1A21, 1D)') "   pour w_spec.     : ", t4-t3
    WRITE (6, '(1A21, 1D)') "   pour pressure    : ", t6-t5
    WRITE (6, '(1A21, 1D)') "   pour temperature : ", t8-t7
    WRITE (6, '(1A21, 1D)') "Temps total gather  : ", tgath
    WRITE (6, '(1A21, 1D)') "Temps total grad    : ", tgrad
    WRITE (6, '(1A21, 1D)') "Temps total scale   : ", tscal
    WRITE (6, '(1A21, 1D)') "Temps total scatter : ", tscat
    WRITE (6, *) "Temps cons_tens", t10-t9
    WRITE (6, *) "Temps total", t10-t9 + t8-t7 + t6-t5 + t4-t3 + t2-t1
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    WRITE (6, *) "============================================================="
    WRITE (6, *) "============================================================="
    WRITE (6, *) "    "
    WRITE (6, *) "    "
    type_test="sansfusion"
    CALL save_values ( type_test,10,n_test,t2-t1,t4-t3,t6-t5,t8-t7,tgath,tgrad,tscal,tscat,t10-t9 )

  END DO

END PROGRAM test
