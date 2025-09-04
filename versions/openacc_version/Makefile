INV=-byteswapio
INFO=-Minfo=accel
DEBUG=
COMPILE=mpif90 -acc -lnvhpcwrapnvtx $(INFO) -O3 $(INV) $(DEBUG)
# COMPILE=mpif90 -acc -gpu=cc80,ptxinfo,keep -lnvhpcwrapnvtx $(INFO) -O3 $(INV) $(DEBUG)

PREPROC=-cpp

# LINK

all : test

test : test.o
	$(COMPILE) -o exe_NV *.o

# PROGRAM

test.o : PROG/test.f90 mod_readers.o mod_grid.o mod_ngrad.o mod_input_param_defs.o initialisation_test.o initialisation.o cons_tens.o finalisation.o mod_save_values.o mod_coloring.o mod_dump.o
	$(COMPILE) -c PROG/test.f90

# MODULES

mod_readers.o : MODULES/mod_readers.f90 mod_grid.o mod_param_defs.o
	$(COMPILE) -c MODULES/mod_readers.f90

mod_grid.o : MODULES/mod_grid.f90 mod_type_defs.o
	$(COMPILE) -c MODULES/mod_grid.f90

mod_type_defs.o : MODULES/mod_type_defs.f90 mod_param_defs.o
	$(COMPILE) $(PREPROC) -c MODULES/mod_type_defs.f90

mod_input_param_defs.o : MODULES/mod_input_param_defs.f90
	$(COMPILE) -c MODULES/mod_input_param_defs.f90

mod_param_defs.o : MODULES/mod_param_defs.f90
	$(COMPILE) -c MODULES/mod_param_defs.f90

mod_ngrad.o : MODULES/mod_ngrad.f90 gather_o.o grad.o scale.o scatter.o mod_input_param_defs.o
	$(COMPILE) -c MODULES/mod_ngrad.f90

mod_dump.o : MODULES/mod_dump.f90
	$(COMPILE) -c MODULES/mod_dump.f90

mod_save_values.o : MODULES/mod_save_values.f90
	$(COMPILE) -c MODULES/mod_save_values.f90

mod_coloring.o : MODULES/mod_coloring.f90 mod_grid.o mod_dump.o
	$(COMPILE) -c MODULES/mod_coloring.f90

# SUBROUTINES & FUNCTIONS

initialisation_test.o : SUBR_FUNC/initialisation_test.f90 mod_readers.o mod_param_defs.o
	$(COMPILE) -c SUBR_FUNC/initialisation_test.f90

initialisation.o : SUBR_FUNC/initialisation.f90 mod_readers.o mod_ngrad.o mod_grid.o
	$(COMPILE) -c SUBR_FUNC/initialisation.f90

gather_o.o : SUBR_FUNC/gather_o.f90 mod_input_param_defs.o
	$(COMPILE) -c SUBR_FUNC/gather_o.f90

grad.o : SUBR_FUNC/grad.f90 mod_input_param_defs.o
	$(COMPILE) -c SUBR_FUNC/grad.f90

scale.o : SUBR_FUNC/scale.f90 mod_input_param_defs.o
	$(COMPILE) -c SUBR_FUNC/scale.f90

scatter.o : SUBR_FUNC/scatter.f90 mod_input_param_defs.o
	$(COMPILE) -c SUBR_FUNC/scatter.f90

wall_impermeable.o : SUBR_FUNC/wall_impermeable.f90
	$(COMPILE) -c SUBR_FUNC/wall_impermeable.f90 

cons_tens.o : SUBR_FUNC/cons_tens.f90
	$(COMPILE) -c SUBR_FUNC/cons_tens.f90

finalisation.o : SUBR_FUNC/finalisation.f90 mod_ngrad.o mod_grid.o mod_readers.o
	$(COMPILE) -c SUBR_FUNC/finalisation.f90

# CLEAN

clean :
	rm -f *.o *.mod exe_NV