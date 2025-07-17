MODULE mod_save_values

IMPLICIT NONE

CONTAINS

  SUBROUTINE save_values ( type_test,nb_char_type_test,n_test,tw,twspe,tpres,ttemp,tgath,tgrad,tscal,tscat,tcons )
    DOUBLE PRECISION, INTENT(IN) :: tgath,tgrad,tscal,tscat,tw,twspe,ttemp,tpres,tcons
    CHARACTER (len = 256), INTENT(IN) :: type_test
    INTEGER, INTENT(IN) :: nb_char_type_test,n_test
    
    CHARACTER (len = 18 ), PARAMETER :: right_path = "../../result_time/"
    CHARACTER (len = 4 ) :: number_test
    CHARACTER (len = 4 ), PARAMETER :: endcsv = ".csv"

    INTEGER :: uniti, length_number_test
    
    IF ( n_test > 999 ) THEN
      WRITE ( number_test, '(1I4)' ) n_test
      length_number_test = 4
    ELSE IF ( n_test > 99 ) THEN
      WRITE ( number_test, '(1I3)' ) n_test
      length_number_test = 3
    ELSE IF ( n_test > 9 ) THEN
      WRITE ( number_test, '(1I2)' ) n_test
      length_number_test = 2
    ELSE
      WRITE ( number_test, '(1I1)' ) n_test
      length_number_test = 1
    END IF

    OPEN ( newunit=uniti, file=right_path//type_test(:nb_char_type_test)//number_test(:length_number_test)//endcsv )

    WRITE(uniti, *) tw
    WRITE(uniti, *) twspe
    WRITE(uniti, *) tpres
    WRITE(uniti, *) ttemp
    WRITE(uniti, *) tgath
    WRITE(uniti, *) tgrad
    WRITE(uniti, *) tscal
    WRITE(uniti, *) tscat
    WRITE(uniti, *) tcons

    CLOSE (uniti)

  END SUBROUTINE

END MODULE mod_save_values