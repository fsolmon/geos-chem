!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: get_ndep_mod.F90
!
! !DESCRIPTION: Module GET\_NDEP\_MOD contains routines for computing the
! accumulated nitrogen dry and wet deposition between emission time steps.
! These variables are needed for soil NOx emission calculations.
!\\
!\\
! This module is basically a simple wrapper module to save out the nitrogen
! dry and wet deposition rates and pass them to HEMCO for soil NOx emission
! calculation (via hcoi\_gc\_main\_mod.F90).
!\\
!\\
! IMPORTANT: Routine RESET\_DEP\_N resets the deposition arrays to zero. It
! is called in hcoi\_gc\_main\_mod.F90 after the emission calculations.
!\\
!\\
! !INTERFACE:
!
MODULE GET_NDEP_MOD
!
! !USES:
!
  USE PRECISION_MOD    ! For GEOS-Chem Precision (fp)

  IMPLICIT NONE
  PRIVATE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC  :: SOIL_DRYDEP
  PUBLIC  :: SOIL_WETDEP
  PUBLIC  :: RESET_DEP_N
  PUBLIC  :: Init_Get_Ndep
!
! !REVISION HISTORY:
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !DEFINED PARAMETERS:
!
  REAL(fp), PARAMETER :: CONVHNO3 = 0.222_fp ! MWN/MWHNO3
  REAL(fp), PARAMETER :: CONVNH4  = 0.777_fp ! MWN/MWNH4
  REAL(fp), PARAMETER :: CONVNH3  = 0.823_fp ! MWN/MWNH3
  REAL(fp), PARAMETER :: CONVNIT  = 0.226_fp ! MWN/MWNIT
!
! !LOCAL VARAIABLES:
!
  ! Species ID flags (formerly in tracerid_mod.F)
  INTEGER             :: id_HNO3
  INTEGER             :: id_NH3
  INTEGER             :: id_NH4
  INTEGER             :: id_NH4aq
  INTEGER             :: id_NIT
  INTEGER             :: id_NITs
  INTEGER             :: id_NO2
  INTEGER             :: id_PAN
#ifdef MOSAIC_SPECIES
  ! FAB (devnotes 11.32): under MAM the aerosol nitrogen deposited to soils is
  ! the MAM NH4/NO3 (interstitial modes 1-3 and cloud-borne), not the STD
  ! NH4/NIT/NITs, which are absent, KPP shadows (zeroed in the troposphere)
  ! or phantoms. MAM NH4 and NO3 have MW 18 and 62 like NH4 and NIT, so the
  ! STD conversion factors apply and dry fluxes [molec/cm2/s] count N atoms.
  INTEGER             :: id_MAMNH4(6) = -1   ! MAMNH41-3, MAMCBNH41-3
  INTEGER             :: id_MAMNO3(6) = -1   ! MAMNO31-3, MAMCBNO31-3
#endif

CONTAINS
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !ROUTINE: soil_drydep
!
! !DESCRIPTION: Subroutine SOIL\_DRYDEP holds dry deposited species
!               [molec/cm2/s]. This is called from dry\_dep\_mod.F.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE SOIL_DRYDEP( I, J, NN, TDRYFX, State_Chm )
!
! !USES:
!
    USE State_Chm_Mod, ONLY : ChmState
!
! !INPUT PARAMETERS:
!
    INTEGER,  INTENT(IN)  :: I          ! I
    INTEGER,  INTENT(IN)  :: J          ! J
    INTEGER,  INTENT(IN)  :: NN         ! Dry Dep Tracer #
    REAL(fp), INTENT(IN)  :: TDRYFX     ! Dry dep flux [molec/cm2/s]
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
!
! !REVISION HISTORY:
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
    ! Update the reservoir if it's a nitrogen species
#ifdef MOSAIC_SPECIES
    IF ( NN == id_NO2  .OR. NN == id_PAN     .OR. &
         NN == id_HNO3 .OR. NN == id_NH3     .OR. &
         NN == id_NH4aq                      .OR. &
         ANY( id_MAMNH4 == NN ) .OR. ANY( id_MAMNO3 == NN ) ) THEN
#else
    IF ( NN == id_NO2  .OR. NN == id_PAN     .OR. &
         NN == id_HNO3 .OR. NN == id_NH3     .OR. &
         NN == id_NH4  .OR. NN == id_NH4aq   .OR. &
         NN == id_NIT  .OR. NN == id_NITs  ) THEN
#endif
       !$OMP CRITICAL
       State_Chm%DryDepNitrogen(I,J) = State_Chm%DryDepNitrogen(I,J) + TDRYFX
       !$OMP END CRITICAL
    ENDIF

  END SUBROUTINE SOIL_DRYDEP
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !ROUTINE: soil_wetdep
!
! !DESCRIPTION: Subroutine SOIL\_WETDEP holds wet deposited species
!               [molec/cm2/s]. This is called from wetscav\_mod.F.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE SOIL_WETDEP( I, J, NN, TWETFX, State_Chm )
!
! !USES:
!
    USE State_Chm_Mod, ONLY : ChmState
!
! !INPUT PARAMETERS:
!
    INTEGER,  INTENT(IN) :: I          ! I
    INTEGER,  INTENT(IN) :: J          ! J
    INTEGER,  INTENT(IN) :: NN         ! Wet Dep Tracer #
    REAL(fp), INTENT(IN) :: TWETFX     ! Wet dep flux [kg/s]
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
!
! !REVISION HISTORY:
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
    ! ckeller (14/04/02)
    REAL(fp)        :: SCAL

    ! ckeller (14/04/02)
    SCAL = 0e+0_fp
    IF ( NN == id_HNO3  ) SCAL = CONVHNO3
    IF ( NN == id_NH3   ) SCAL = CONVNH3
    IF ( NN == id_NH4   ) SCAL = CONVNH4
    IF ( NN == id_NH4aq ) SCAL = CONVNH4
#ifdef MOSAIC_SPECIES
    ! FAB (devnotes 11.32): MAM aerosol N instead of STD NH4/NIT/NITs
    IF ( NN == id_NH4   ) SCAL = 0e+0_fp
    IF ( ANY( id_MAMNH4 == NN ) ) SCAL = CONVNH4
    IF ( ANY( id_MAMNO3 == NN ) ) SCAL = CONVNIT
#else
    IF ( NN == id_NIT   ) SCAL = CONVNIT
    IF ( NN == id_NITs  ) SCAL = CONVNIT
#endif

    IF ( SCAL > 0e+0_fp ) THEN
       State_Chm%WetDepNitrogen(I,J) = State_Chm%WetDepNitrogen(I,J) + &
                                       ( TWETFX * SCAL )
    ENDIF

  END SUBROUTINE SOIL_WETDEP
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !ROUTINE: reset_dep_N
!
! !DESCRIPTION: Subroutine RESET\_DEP\_N resets the dry and wet deposition
!               arrays and variables so that they can be refilled.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE RESET_DEP_N( State_Chm )
!
! !USES:
!
    USE State_Chm_Mod,      ONLY : ChmState
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
!
! !REVISION HISTORY:
!  03 Apr 2014 - C. Keller   - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC

    ! Reset all variables
    State_Chm%DryDepNitrogen = 0e+0_fp
    State_Chm%WetDepNitrogen = 0e+0_fp

  END SUBROUTINE RESET_DEP_N
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Init_Get_Ndep
!
! !DESCRIPTION: Routine INIT\_GET\_NDEP allocates all module arrays.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Init_Get_Ndep( Input_Opt, State_Chm, State_Diag, RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE State_Chm_Mod,      ONLY : Ind_
    USE Input_Opt_Mod,      ONLY : OptInput
    USE State_Chm_Mod,      ONLY : ChmState
    USE State_Diag_Mod,     ONLY : DgnState
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt   ! Input Options object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag  ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC          ! Success or failure
!
! !REVISION HISTORY:
!  25 Jul 2014 - R. Yantosca - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC

    ! Initialize
    RC = GC_SUCCESS

    ! Exit immediately if it's a dry-run
    IF ( Input_Opt%DryRun ) RETURN

    ! Define species ID flags
    id_HNO3  = Ind_('HNO3' )
    id_NH3   = Ind_('NH3'  )
    id_NH4   = Ind_('NH4'  )
    id_NH4aq = Ind_('NH4aq')
    id_NIT   = Ind_('NIT'  )
    id_NITs  = Ind_('NITs' )
    id_NO2   = Ind_('NO2'  )
    id_PAN   = Ind_('PAN'  )
#ifdef MOSAIC_SPECIES
    id_MAMNH4 = (/ Ind_('MAMNH41'  ), Ind_('MAMNH42'  ), Ind_('MAMNH43'  ), &
                   Ind_('MAMCBNH41'), Ind_('MAMCBNH42'), Ind_('MAMCBNH43') /)
    id_MAMNO3 = (/ Ind_('MAMNO31'  ), Ind_('MAMNO32'  ), Ind_('MAMNO33'  ), &
                   Ind_('MAMCBNO31'), Ind_('MAMCBNO32'), Ind_('MAMCBNO33') /)
    ! Absent species (-1/0) must never match a species index NN >= 1
    WHERE ( id_MAMNH4 <= 0 ) id_MAMNH4 = -1
    WHERE ( id_MAMNO3 <= 0 ) id_MAMNO3 = -1
#endif

  END SUBROUTINE Init_Get_Ndep
!EOC
END MODULE GET_NDEP_MOD
