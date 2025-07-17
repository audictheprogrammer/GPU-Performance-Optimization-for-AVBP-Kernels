MODULE mod_param_defs

IMPLICIT NONE

  INTEGER, PARAMETER :: log_file = 22
  INTEGER, PARAMETER :: NO_ = 0
  INTEGER, PARAMETER :: strl = 240
  INTEGER, PARAMETER :: pr = SELECTED_REAL_KIND(15, 307)
  INTEGER, PARAMETER :: spr = selected_real_kind(6, 37)
  INTEGER, PARAMETER :: SOLVER_TYPE_NS = 1
  INTEGER, PARAMETER :: max_bnd_patch = 200
  INTEGER, PARAMETER :: maxspec = 100
  INTEGER, PARAMETER :: maxfic  = 200
  INTEGER, PARAMETER :: maxreac = 50
  
  DOUBLE PRECISION, PARAMETER :: zerod = 0.0d0
  REAL(spr), PARAMETER :: fzero   = 0.0_spr
  REAL(pr), PARAMETER :: zero = 0.0_pr
  REAL(pr), PARAMETER :: one = 1.0_pr
  REAL(pr), PARAMETER :: two = 2.0_pr
  REAL(pr), PARAMETER :: three = 3.0_pr
  REAL(pr), PARAMETER :: eps6 = 0.1_pr ** 6
  REAL(pr), PARAMETER :: eps13 = 0.1_pr ** 13
  REAL(pr), PARAMETER :: eps20 = 0.1_pr ** 20
  REAL(pr), PARAMETER :: percent = 0.01_pr
  REAL(pr), PARAMETER :: half = one/two
  REAL(pr), PARAMETER :: third = one/three
  REAL(pr), PARAMETER :: pi = 3.141592653589793_pr

END MODULE mod_param_defs
