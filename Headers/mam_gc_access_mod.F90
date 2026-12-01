!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: mam_gc_access_mod.F90
!
! !DESCRIPTION: Small read-only accessors for MAM aerosol mass in GEOS-Chem
!  units, for code OUTSIDE the KPP integrator that would otherwise read the
!  standard-aerosol tracers.
!
!  FAB (MAM-decouple-std, Step 5). Rationale and the rule this module exists to
!  serve (devnotes 11.22):
!
!    * Values consumed INSIDE the KPP integrator -- the C() array as seen by
!      Integrate and by the rate-law functions it calls -- must come from the
!      SHADOW (MAM_KPP_Shadow_In/Out in mam_driv_mod). Those functions are
!      re-evaluated many times within one step while the species are evolving,
!      so they have to see the integrated value, not a frozen pre-step copy.
!      Do NOT replace those with the accessors here.
!
!    * Values read OUTSIDE the integration, i.e. anything doing
!      State_Chm%Species(id_<STD>)%Conc(I,J,L) before or after KPP, should use
!      MAM explicitly. There is no consistency constraint there, and the STD
!      tracer is at best a copy of MAM (NIT/NITs since Step 3b) and at worst not
!      a copy at all (SALA/SALC are never shadowed -- they are a parallel legacy
!      sea-salt population with their own emissions and removal).
!
!  Deliberately a LEAF module: it uses only State_Chm_Mod (for Ind_) and
!  precision_mod, resolving species by NAME rather than through
!  modal_aero_data. That keeps it free of the MAM library build guards, lets it
!  compile unconditionally, and avoids the dependency cycles that would follow
!  from pulling mam_driv_mod (physics_buffer, physics_types, constituents) into
!  light modules such as photolysis_mod.
!
!  Lives in Headers/ (moved from GeosCore/ for the SET_SO2 cloud-pH fix,
!  devnotes 11.24.5) so that the KPP library, which cannot depend on GeosCore,
!  can use it too.
!
!  UNITS: whatever State_Chm%Species(:)%Conc currently holds -- these routines
!  only sum existing species, they never convert. Ratios of two accessors are
!  therefore always unit-safe, which is how they are meant to be used.
!
!  MODE CONVENTION: the trailing digit of the species name is the MAM mode,
!  1 = accumulation, 2 = Aitken, 3 = coarse. MAM_INIT asserts this ordering
!  against modeptr_accum/aitken/coarse and stops the run if it ever changes,
!  so the name-based lookup here is safe.
!
!  "Fine" = accumulation + Aitken, matching exactly what feeds the KPP NIT
!  shadow; "coarse" = mode 3, matching NITs.
!
! !INTERFACE:
!
MODULE Mam_Gc_Access_Mod
!
! !USES:
!
  USE Precision_Mod
  USE State_Chm_Mod, ONLY : ChmState, Ind_

  IMPLICIT NONE
  PRIVATE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC :: MAM_Init_Access
  PUBLIC :: MAM_NO3_Fine,     MAM_NO3_Coarse
  PUBLIC :: MAM_NO3_Coarse_SS, MAM_SeaSaltShare_Coarse
  PUBLIC :: MAM_SeaSalt_Fine, MAM_SeaSalt_Coarse
  PUBLIC :: MAM_SO4_Fine,     MAM_SO4_Coarse
  PUBLIC :: MAM_NH4_Fine,     MAM_NH4_Coarse
  PUBLIC :: MAM_Na_Fine,      MAM_Na_Coarse
  PUBLIC :: MAM_Cl_Fine,      MAM_Cl_Coarse
  PUBLIC :: MAM_SeaSaltMW_Coarse
  PUBLIC :: MAM_Ca_Fine,      MAM_Ca_Coarse
  PUBLIC :: MAM_DustMW,       MAM_SeaSaltMW
  PUBLIC :: MAM_CB_Ions
  PUBLIC :: MAM_Init_CldUptake
  PUBLIC :: MAM_Set_CldGasFrac, MAM_Get_CldGasFrac
  PUBLIC :: MAM_Set_CldUptkDone, MAM_CldUptkDone
  PUBLIC :: MAM_Access_Check
  PUBLIC :: MAM_CBCycleTau
  PUBLIC :: MAM_CldHalCB,     MAM_CBCl_Fine, MAM_CBCl_Coarse
  PUBLIC :: MAM_SSGateCont
  PUBLIC :: MAM_SSCpHMosaic
  PUBLIC :: MAM_PhotAer
  PUBLIC :: MAM_SSAlk
  PUBLIC :: MAM_ActSs2Conv,   MAM_ActSs2CB, MAM_ActFiMax, MAM_CBVdFog
  PUBLIC :: MAM_JNitFine,     MAM_JNitsSS,  MAM_JNitsDust
  PUBLIC :: MAM_Set_ActLnSg,  MAM_ActFrac
  PUBLIC :: MAM_Access_Ready
!
! !PRIVATE DATA:
!
  ! Cached GC species indices per MAM mode (-1 = species not carried).
  INTEGER, SAVE :: id_NO3 (3) = -1   ! MAMNO31/2/3   nitrate
  INTEGER, SAVE :: id_SSLT(3) = -1   ! MAMSSLT1/2/3  sea salt (Na+ only in the
                                     !               MOSAIC build)
  INTEGER, SAVE :: id_CL  (3) = -1   ! MAMCL1/2/3    chloride
  INTEGER, SAVE :: id_SO4 (3) = -1   ! MAMSO41/2/3   sulfate (incl. primary
                                     !               sea-salt SO4 when emitted)
  INTEGER, SAVE :: id_NH4 (3) = -1   ! MAMNH41/2/3   ammonium
  ! For MAM_PhotAer (Cloud-J aerosol). Mode 4 = primary carbon.
  INTEGER, SAVE :: id_BC  (4) = -1   ! MAMBC1/3/4    black carbon
  INTEGER, SAVE :: id_POM (4) = -1   ! MAMPOM1/3/4   primary organic matter
  INTEGER, SAVE :: id_SOA (3) = -1   ! MAMSOA1/2/3   secondary organic
  INTEGER, SAVE :: id_MOM (4) = -1   ! MAMMOM1-4     marine organics (if any)
  INTEGER, SAVE :: id_DST (3) = -1   ! MAMDUST1/2/3  dust
  INTEGER, SAVE :: id_CA  (3) = -1   ! MAMCA1/2/3    dust Ca (MOSAIC)
  INTEGER, SAVE :: id_CO3 (3) = -1   ! MAMCO31/2/3   dust carbonate (MOSAIC)
  ! Cloud-borne counterparts (MAMCB<x><m>), for the cloud pH (SET_SO2).
  INTEGER, SAVE :: id_CBSO4 (3) = -1, id_CBNH4(3) = -1, id_CBNO3(3) = -1
  INTEGER, SAVE :: id_CBSSLT(3) = -1, id_CBCL (3) = -1, id_CBCA (3) = -1
  ! FAB (devnotes 11.25.23-26, hardwired 11.29): MAM cloud chemistry. The
  ! cloud pH uses the cloud-borne ions / FC; the aqueous SO4 is split over
  ! the CB modes by number. The cloud-water uptake of NH3/HNO3/HCl into CB
  ! (E3SM setsox): SET_SO2 stores the in-cloud GAS-PHASE fraction of each
  ! total at its cloud pH (cldGasFrac(:,:,:,1:3) = NH3, HNO3, HCl; < 0 = no
  ! cloud pH this step); mam_driv applies the transfer and flags the cell in
  ! cldUptkMask, which wetscav reads to skip the liquid-cloud rainout of the
  ! three gases. Removed: the options mam_cldph_mode 0/2, mam_cldph_caf,
  ! mam_cldchem_uptake 0, mam_cldchem_so4_bynum 0 and all env overrides (tag
  ! rc3-2026-11); their keys are still accepted in &cldchem_input at the
  ! rc3 values, any other value stops the run (nmlErr).
  ! Kept in &cldchem_input:
  !   mam_cb_cycle_tau      CB cloud-cycling time scale [h], default 2
  !                         (11.25.27; <= 0 = off)
  !   mam_cldchem_halide_cb in-cloud Cl- of the KPP cloud halogen paths from
  !                         the cloud-borne Cl- (MAMCBCL / in-cloud LWC)
  !                         instead of the STD gas HCl + 0.7 fine + coarse
  !                         interstitial Cl- (11.25.31). Default 0 (= rc3);
  !                         to test with the Br-/I- passengers (11.27).
  REAL(fp), SAVE :: cbCycTau  = 2.0_fp
  LOGICAL,  SAVE :: cldHalCB  = .FALSE.
  ! Reason MAM_INIT must stop, set while reading the namelist (11.29)
  CHARACTER(LEN=120), SAVE :: nmlErr = ''
  ! FAB (devnotes 11.25.28): KPP sea-salt alkalinity SALAAL/SALCAL and the
  ! halogen acidity gate f_Alk_SSA/SSC taken from MOSAIC CaCO3 (sea-salt
  ! share) instead of the emitted STD tracers; hardwired 11.29 (former switch
  ! mam_ssalk_shadow, env MAM_SSALK; the STD-tracer gate is kept only above
  ! the tropopause). Needs the pseudo-Ca sea-salt emission
  ! (HEMCO 5010 SSNamf 0.349 + 5012 SSCamf 0.0335, devnotes 11.25.20); the
  ! two ratios are per mol emitted Na and must match those factors (namelist
  ! &ssalk_input mam_ssalk_ca_na, mam_ssalk_a0_na, if the factors change):
  !   ssCaNa = (0.0335/40.08) / (0.349/22.99)                       = 0.0551
  !   ssA0Na = 2 (Ca - SO4)/Na, SO4/Na = (0.077/96.06)/(0.349/22.99) = 0.0528
  !          = 4.5e-3 eq/mol Na (= 0.069 eq/kg salt, the STD 0.07)
  REAL(fp), SAVE :: ssCaNa      = 0.0551_fp
  REAL(fp), SAVE :: ssA0Na      = 4.52e-3_fp
  ! FAB TEST (2026-11-23): continuous sea-salt halogen gate. NOT ADOPTED
  ! (FS 2026-12-01, devnotes 11.38.8): binary gate kept, this switch is to be
  ! removed when the binary gate is hardwired, after the noalk/sscph tests.
  ! &ssalk_input mam_ssalk_gate_cont = 1 makes the KPP sea-salt acid/alkaline
  ! paths active whenever f_Acid/f_Alk > 0 (area x f weighting kept) instead
  ! of the STD 1 % switch (SSx_is_Alk = f_Alk > 0.01). Default 0 = rc3/STD.
  LOGICAL,  SAVE :: ssGateCont  = .FALSE.
  ! FAB TEST (2026-12-01): coarse sea-salt H+ for KPP from MOSAIC (devnotes
  ! 11.38.9). Candidate to hardwire with the binary gate, pending the C48 sscph test.
  ! &ssalk_input mam_ssc_ph_mosaic = 1 sets H%H_conc_SSC from the MOSAIC
  ! coarse-mode (mode 3) H+ (IsorropAeropH slot 2, filled in MAM_to_HETRATES)
  ! instead of the STD constant pH 5 (register #10). Default 0 = pH 5.
  LOGICAL,  SAVE :: sscPHMosaic = .FALSE.
  ! FAB (devnotes 11.25.29, 11.25.36-40; hardwired 11.29): MAM wet removal
  ! and activation, rc3 choices fixed in code (wetscav_mod, mam_driv_mod):
  !  - washout: coarse mode with the STD coarse-aerosol formula, other modes
  !    APM table, x the STD fine snow/rain ratio below 268 K
  !  - stratiform rainout: CB only, in-cloud fraction min(1, Q/(K CWC)),
  !    CWC = Q dt + (QL+QI) rho 1e-3 (Luo-type, CLDF bounds the raining
  !    area); interstitial rained out like STD in ice cloud (T < 237 K)
  !  - activation cloud fraction: liquid part of CLDF with the Henning et al.
  !    (2004) cutoff (none at ice mass fraction >= actFiMax)
  !  - activated fraction: lognormal fm (mass) / fn (number) above Dc
  ! Removed: rainout areas 0 (legacy), 2 (STD area), 3 (CWC floor); act phase
  ! 0/1; the (Dgn/Dc)^3 ramp; washout switches off; env MAM_WASHCS,
  ! MAM_WASHSNOW, MAM_RAINAREA, MAM_ACTPHASE, MAM_ACTLOGN, MAM_CB_VDFOG
  ! (tag rc3-2026-11). Their &mamdep_input keys are still read and must hold
  ! the rc3 values (else nmlErr). Parameters kept in &mamdep_input:
  !   mam_act_ss_conv  supersaturation [%] for convective activation  (0.5)
  !   mam_act_ss_cb    supersaturation [%] for CB activation          (0.3)
  !   mam_act_fimax    Henning ice mass fraction cutoff [1]            (0.2)
  !   mam_cb_vdfog     CB fog-droplet deposition velocity [m/s] (vdiff,
  !                    11.25.33; 0 = off)                              (0.006)
  REAL(fp), SAVE :: actSs2Conv    = 2.5e-5_fp    ! (S [-])^2, S = 0.5 %
  REAL(fp), SAVE :: actSs2CB      = 9.0e-6_fp    ! (S [-])^2, S = 0.3 %
  REAL(fp), SAVE :: actFiMax      = 0.2_fp
  REAL(fp), SAVE :: cbVdFog       = 0.006_fp
  ! FAB (devnotes 11.25.18, 11.29): aerosol-nitrate photolysis J/J(HNO3) in
  ! the MAM build, &mamphot_input (photolysis_mod). They replace the
  ! geoschem_config.yml NIT_Jscale/NITs_Jscale, which have an STD meaning:
  !   mam_jnit_fine   fine nitrate, modes 1-2 (x sea-salt FAC)      (100)
  !   mam_jnits_ss    coarse nitrate, sea-salt share of mode 3       (1)
  !   mam_jnits_dust  coarse nitrate, dust share of mode 3           (1)
  ! (the last replaces env MAM_JNITS_DUST)
  REAL(fp), SAVE :: jNitFine      = 100.0_fp
  REAL(fp), SAVE :: jNitsSS       = 1.0_fp
  REAL(fp), SAVE :: jNitsDust     = 1.0_fp
  REAL(fp), SAVE :: actLnSg(4)    = 0.0_fp   ! ln(sigma_g) per mode (MAM_INIT)
  REAL(fp), SAVE, ALLOCATABLE :: cldGasFrac(:,:,:,:)
  LOGICAL,  SAVE, ALLOCATABLE :: cldUptkMask(:,:,:)
  LOGICAL, SAVE :: isReady    = .FALSE.

CONTAINS

!------------------------------------------------------------------------------
! Resolve and cache the species indices. Idempotent. Called explicitly from
! MAM_INIT, and lazily by the accessors, so no call-ordering dependency exists.
!------------------------------------------------------------------------------
  SUBROUTINE MAM_Init_Access()

    IF ( isReady ) RETURN

    id_NO3 (1) = Ind_('MAMNO31' ) ; id_NO3 (2) = Ind_('MAMNO32' )
    id_NO3 (3) = Ind_('MAMNO33' )
    id_SSLT(1) = Ind_('MAMSSLT1') ; id_SSLT(2) = Ind_('MAMSSLT2')
    id_SSLT(3) = Ind_('MAMSSLT3')
    id_CL  (1) = Ind_('MAMCL1'  ) ; id_CL  (2) = Ind_('MAMCL2'  )
    id_CL  (3) = Ind_('MAMCL3'  )
    id_SO4 (1) = Ind_('MAMSO41' ) ; id_SO4 (2) = Ind_('MAMSO42' )
    id_SO4 (3) = Ind_('MAMSO43' )
    id_NH4 (1) = Ind_('MAMNH41' ) ; id_NH4 (2) = Ind_('MAMNH42' )
    id_NH4 (3) = Ind_('MAMNH43' )
    id_BC  (1) = Ind_('MAMBC1'  ) ; id_BC  (3) = Ind_('MAMBC3'  )
    id_BC  (4) = Ind_('MAMBC4'  )
    id_POM (1) = Ind_('MAMPOM1' ) ; id_POM (3) = Ind_('MAMPOM3' )
    id_POM (4) = Ind_('MAMPOM4' )
    id_SOA (1) = Ind_('MAMSOA1' ) ; id_SOA (2) = Ind_('MAMSOA2' )
    id_SOA (3) = Ind_('MAMSOA3' )
    id_MOM (1) = Ind_('MAMMOM1' ) ; id_MOM (2) = Ind_('MAMMOM2' )
    id_MOM (3) = Ind_('MAMMOM3' ) ; id_MOM (4) = Ind_('MAMMOM4' )
    id_DST (1) = Ind_('MAMDUST1') ; id_DST (2) = Ind_('MAMDUST2')
    id_DST (3) = Ind_('MAMDUST3')
    id_CA  (1) = Ind_('MAMCA1'  ) ; id_CA  (2) = Ind_('MAMCA2'  )
    id_CA  (3) = Ind_('MAMCA3'  )
    id_CO3 (1) = Ind_('MAMCO31' ) ; id_CO3 (2) = Ind_('MAMCO32' )
    id_CO3 (3) = Ind_('MAMCO33' )
    CALL CBIds( 'SO4' , id_CBSO4  ) ; CALL CBIds( 'NH4', id_CBNH4 )
    CALL CBIds( 'NO3' , id_CBNO3  ) ; CALL CBIds( 'SSLT', id_CBSSLT )
    CALL CBIds( 'CL'  , id_CBCL   ) ; CALL CBIds( 'CA' , id_CBCA  )

    CALL Read_CldChem_Nml()
    CALL Read_SSAlk_Nml()
    CALL Read_MamDep_Nml()
    CALL Read_MamPhot_Nml()
    isReady = .TRUE.

  CONTAINS

    ! &cldchem_input (see cbCycTau). Removed-option keys are read and must
    ! keep their rc3 values; absent group or file = defaults.
    SUBROUTINE Read_CldChem_Nml()
      INTEGER  :: ios, iu
      INTEGER  :: mam_cldph_mode, mam_cldchem_uptake, mam_cldchem_so4_bynum
      INTEGER  :: mam_cldchem_halide_cb
      REAL(fp) :: mam_cldph_caf, mam_cb_cycle_tau
      NAMELIST /cldchem_input/ mam_cldph_mode, mam_cldph_caf,               &
                               mam_cldchem_uptake, mam_cldchem_so4_bynum,    &
                               mam_cb_cycle_tau, mam_cldchem_halide_cb
      mam_cldph_mode        = 1
      mam_cldph_caf         = 1.0_fp
      mam_cldchem_uptake    = 1
      mam_cldchem_so4_bynum = 1
      mam_cb_cycle_tau      = cbCycTau
      mam_cldchem_halide_cb = 0
      OPEN( NEWUNIT=iu, FILE='namelist', STATUS='OLD', ACTION='READ',        &
            IOSTAT=ios )
      IF ( ios /= 0 ) RETURN
      READ( iu, NML=cldchem_input, IOSTAT=ios )
      CLOSE( iu )
      IF ( ios > 0 ) nmlErr = 'cannot read &cldchem_input in namelist'
      IF ( ios /= 0 ) RETURN
      IF ( mam_cldph_mode /= 1 .OR. mam_cldph_caf /= 1.0_fp .OR.             &
           mam_cldchem_uptake /= 1 .OR. mam_cldchem_so4_bynum /= 1 )         &
         nmlErr = '&cldchem_input asks for a removed option (cldph_mode/'    &
                  // 'caf/uptake/so4_bynum), see devnotes 11.29'
      cbCycTau = mam_cb_cycle_tau
      cldHalCB = ( mam_cldchem_halide_cb == 1 )
    END SUBROUTINE Read_CldChem_Nml

    ! &ssalk_input: mam_ssalk_ca_na, mam_ssalk_a0_na (see ssCaNa); the former
    ! switch mam_ssalk_shadow is read and must be 1. Absent group = defaults.
    SUBROUTINE Read_SSAlk_Nml()
      INTEGER  :: ios, iu
      INTEGER  :: mam_ssalk_shadow, mam_halide_passenger
      INTEGER  :: mam_ssalk_gate_cont                    ! FAB TEST 2026-11-23
      INTEGER  :: mam_ssc_ph_mosaic                      ! FAB TEST 2026-12-01
      REAL(fp) :: mam_ssalk_ca_na, mam_ssalk_a0_na
      NAMELIST /ssalk_input/ mam_ssalk_shadow, mam_ssalk_ca_na, mam_ssalk_a0_na, &
                             mam_halide_passenger, mam_ssalk_gate_cont, &
                             mam_ssc_ph_mosaic
      mam_ssalk_shadow = 1
      mam_halide_passenger = 1
      mam_ssalk_gate_cont  = 0
      mam_ssc_ph_mosaic    = 0
      mam_ssalk_ca_na  = ssCaNa
      mam_ssalk_a0_na  = ssA0Na
      OPEN( NEWUNIT=iu, FILE='namelist', STATUS='OLD', ACTION='READ',        &
            IOSTAT=ios )
      IF ( ios /= 0 ) RETURN
      READ( iu, NML=ssalk_input, IOSTAT=ios )
      CLOSE( iu )
      IF ( ios > 0 ) nmlErr = 'cannot read &ssalk_input in namelist'
      IF ( ios /= 0 ) RETURN
      IF ( mam_ssalk_shadow /= 1 ) nmlErr = '&ssalk_input mam_ssalk_shadow ' &
         // '/= 1 asks for a removed option, see devnotes 11.29'
      IF ( mam_halide_passenger /= 1 ) nmlErr = '&ssalk_input mam_halide_passenger ' &
         // '/= 1 asks for a removed option, see devnotes 11.31'
      IF ( mam_ssalk_ca_na > 0.0_fp ) ssCaNa = mam_ssalk_ca_na
      IF ( mam_ssalk_a0_na > 0.0_fp ) ssA0Na = mam_ssalk_a0_na
      ssGateCont = ( mam_ssalk_gate_cont == 1 )
      sscPHMosaic = ( mam_ssc_ph_mosaic == 1 )
    END SUBROUTINE Read_SSAlk_Nml

    ! &mamdep_input (see actSs2Conv). Removed-option keys are read and must
    ! keep their rc3 values; absent group or file = defaults.
    SUBROUTINE Read_MamDep_Nml()
      INTEGER  :: ios, iu
      INTEGER  :: mam_wash_coarse_std, mam_wash_snow, mam_rainout_area
      INTEGER  :: mam_act_phase, mam_act_lognormal
      REAL(fp) :: mam_act_ss_conv, mam_act_ss_cb, mam_act_fimax, mam_cb_vdfog
      NAMELIST /mamdep_input/ mam_wash_coarse_std, mam_wash_snow,            &
                              mam_rainout_area, mam_act_phase,               &
                              mam_act_lognormal, mam_act_ss_conv,            &
                              mam_act_ss_cb, mam_act_fimax, mam_cb_vdfog
      mam_wash_coarse_std = 1
      mam_wash_snow       = 1
      mam_rainout_area    = 1
      mam_act_phase       = 2
      mam_act_lognormal   = 1
      mam_act_ss_conv     = 0.5_fp
      mam_act_ss_cb       = 0.3_fp
      mam_act_fimax       = actFiMax
      mam_cb_vdfog        = cbVdFog
      OPEN( NEWUNIT=iu, FILE='namelist', STATUS='OLD', ACTION='READ',        &
            IOSTAT=ios )
      IF ( ios /= 0 ) RETURN
      READ( iu, NML=mamdep_input, IOSTAT=ios )
      CLOSE( iu )
      IF ( ios > 0 ) nmlErr = 'cannot read &mamdep_input in namelist'
      IF ( ios /= 0 ) RETURN
      IF ( mam_wash_coarse_std /= 1 .OR. mam_wash_snow /= 1 .OR.              &
           mam_rainout_area /= 1 .OR. mam_act_phase /= 2 .OR.                 &
           mam_act_lognormal /= 1 )                                           &
         nmlErr = '&mamdep_input asks for a removed option (wash/rainout_' &
                // 'area/act_phase/act_lognormal), see devnotes 11.29'
      IF ( mam_act_ss_conv <= 0.0_fp .OR. mam_act_ss_cb <= 0.0_fp .OR.        &
           mam_act_fimax   <= 0.0_fp .OR. mam_cb_vdfog  <  0.0_fp )           &
         nmlErr = '&mamdep_input: act_ss_conv/act_ss_cb/act_fimax must be '  &
                // '> 0 and cb_vdfog >= 0'
      ! Supersaturations given in %; the code uses S^2 (S as a fraction)
      actSs2Conv = ( mam_act_ss_conv / 100.0_fp )**2
      actSs2CB   = ( mam_act_ss_cb   / 100.0_fp )**2
      actFiMax   = mam_act_fimax
      cbVdFog    = mam_cb_vdfog
    END SUBROUTINE Read_MamDep_Nml

    ! &mamphot_input (see jNitFine). Absent group or file = defaults.
    SUBROUTINE Read_MamPhot_Nml()
      INTEGER  :: ios, iu
      REAL(fp) :: mam_jnit_fine, mam_jnits_ss, mam_jnits_dust
      NAMELIST /mamphot_input/ mam_jnit_fine, mam_jnits_ss, mam_jnits_dust
      mam_jnit_fine  = jNitFine
      mam_jnits_ss   = jNitsSS
      mam_jnits_dust = jNitsDust
      OPEN( NEWUNIT=iu, FILE='namelist', STATUS='OLD', ACTION='READ',        &
            IOSTAT=ios )
      IF ( ios /= 0 ) RETURN
      READ( iu, NML=mamphot_input, IOSTAT=ios )
      CLOSE( iu )
      IF ( ios > 0 ) nmlErr = 'cannot read &mamphot_input in namelist'
      IF ( ios /= 0 ) RETURN
      IF ( mam_jnit_fine < 0.0_fp .OR. mam_jnits_ss < 0.0_fp .OR.             &
           mam_jnits_dust < 0.0_fp )                                          &
         nmlErr = '&mamphot_input: J factors must be >= 0'
      jNitFine  = mam_jnit_fine
      jNitsSS   = mam_jnits_ss
      jNitsDust = mam_jnits_dust
    END SUBROUTINE Read_MamPhot_Nml

    SUBROUTINE CBIds( ion, ids )
      CHARACTER(LEN=*), INTENT(IN)  :: ion
      INTEGER,          INTENT(OUT) :: ids(3)
      INTEGER                       :: m
      CHARACTER(LEN=1)              :: cm
      DO m = 1, 3
         WRITE( cm, '(i1)' ) m
         ids(m) = Ind_( 'MAMCB' // TRIM( ion ) // cm )
      END DO
    END SUBROUTINE CBIds

  END SUBROUTINE MAM_Init_Access

!------------------------------------------------------------------------------
  FUNCTION MAM_Access_Ready() RESULT( yes )
    LOGICAL :: yes
    yes = isReady
  END FUNCTION MAM_Access_Ready

!------------------------------------------------------------------------------
! FAB (devnotes 11.29): checks for the hardwired MAM physics; returns a blank
! string if fine, else the reason MAM_INIT must stop (missing species, or a
! namelist key asking for a removed option). Replaces the silent fallbacks
! of the former switches.
!------------------------------------------------------------------------------
  FUNCTION MAM_Access_Check() RESULT( msg )
    CHARACTER(LEN=120) :: msg
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    msg = nmlErr
    IF ( ANY( id_CBSO4 <= 0 ) .OR. ANY( id_CBNH4 <= 0 ) .OR.                  &
         ANY( id_CBNO3 <= 0 ) .OR. ANY( id_CBSSLT <= 0 ) .OR.                 &
         ANY( id_CBCL  <= 0 ) )                                               &
       msg = 'cloud pH needs MAMCB SO4/NH4/NO3/SSLT/CL in modes 1-3'
    IF ( ANY( id_SSLT <= 0 ) .OR. ANY( id_CA <= 0 ) .OR. ANY( id_CO3 <= 0 ) ) &
       msg = 'sea-salt alkalinity needs MAM SSLT/CA/CO3 in modes 1-3'
  END FUNCTION MAM_Access_Check

  FUNCTION MAM_CBCycleTau() RESULT( tau )
    REAL(fp) :: tau
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    tau = cbCycTau
  END FUNCTION MAM_CBCycleTau

  ! FAB (devnotes 11.25.31): cloud-borne halides switch and the cloud-borne
  ! Cl- per size group (box means, Conc units), fine = modes 1-2, coarse = 3
  FUNCTION MAM_CldHalCB() RESULT( yes )
    LOGICAL :: yes
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    yes = cldHalCB
  END FUNCTION MAM_CldHalCB

  ! FAB TEST (2026-11-23): continuous sea-salt halogen gate switch
  FUNCTION MAM_SSGateCont() RESULT( yes )
    LOGICAL :: yes
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    yes = ssGateCont
  END FUNCTION MAM_SSGateCont

  ! FAB TEST (2026-12-01): coarse sea-salt H+ for KPP from MOSAIC mode 3
  FUNCTION MAM_SSCpHMosaic() RESULT( yes )
    LOGICAL :: yes
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    yes = sscPHMosaic
  END FUNCTION MAM_SSCpHMosaic

  FUNCTION MAM_CBCl_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_CBCL(1:2), I, J, L )
  END FUNCTION MAM_CBCl_Fine

  FUNCTION MAM_CBCl_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_CBCL(3:3), I, J, L )
  END FUNCTION MAM_CBCl_Coarse

!------------------------------------------------------------------------------
! Sum of the non-negative concentrations of ids(:) in box (I,J,L).
! Absent species (id <= 0) contribute nothing.
!------------------------------------------------------------------------------
  FUNCTION SumPos( State_Chm, ids, I, J, L ) RESULT( c )

    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: ids(:), I, J, L
    REAL(fp)                   :: c
    INTEGER                    :: k

    c = 0.0_fp
    DO k = 1, SIZE( ids )
       IF ( ids(k) <= 0 ) CYCLE
       c = c + MAX( State_Chm%Species(ids(k))%Conc(I,J,L), 0.0_fp )
    END DO

  END FUNCTION SumPos

!------------------------------------------------------------------------------
! MAM fine-mode (accumulation + Aitken) nitrate. Analogue of STD NIT.
!------------------------------------------------------------------------------
  FUNCTION MAM_NO3_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_NO3(1:2), I, J, L )
  END FUNCTION MAM_NO3_Fine

!------------------------------------------------------------------------------
! MAM coarse-mode nitrate. Analogue of STD NITs.
!------------------------------------------------------------------------------
  FUNCTION MAM_NO3_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_NO3(3:3), I, J, L )
  END FUNCTION MAM_NO3_Coarse

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.17): coarse nitrate on the sea-salt share of the coarse
! mode, i.e. MAM_NO3_Coarse x GCMAM(3)%fss (sea-salt share of the mode dry
! volume, set in MAM_to_HETRATES). This is the STD meaning of NITs (nitrate on
! coarse sea salt) and matches the SSC slot volume xVol(12) that the N2O5 rate
! law divides by. Coarse = mode 3, as id_*(3) throughout this module.
!------------------------------------------------------------------------------
  FUNCTION MAM_NO3_Coarse_SS( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    c = 0.0_fp
    IF ( .NOT. ASSOCIATED( State_Chm%GCMAM ) ) RETURN
    IF ( SIZE( State_Chm%GCMAM ) < 3 ) RETURN
    IF ( .NOT. ASSOCIATED( State_Chm%GCMAM(3)%fss ) ) RETURN
    c = MAM_NO3_Coarse( State_Chm, I, J, L ) * State_Chm%GCMAM(3)%fss(I,J,L)
  END FUNCTION MAM_NO3_Coarse_SS

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.18): sea-salt share [0-1] of the coarse-mode dry volume
! (GCMAM(3)%fss, set in MAM_to_HETRATES). 1 if not available (STD-like: all
! coarse nitrate treated as sea-salt nitrate).
!------------------------------------------------------------------------------
  FUNCTION MAM_SeaSaltShare_Coarse( State_Chm, I, J, L ) RESULT( f )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: f
    f = 1.0_fp
    IF ( .NOT. ASSOCIATED( State_Chm%GCMAM ) ) RETURN
    IF ( SIZE( State_Chm%GCMAM ) < 3 ) RETURN
    IF ( .NOT. ASSOCIATED( State_Chm%GCMAM(3)%fss ) ) RETURN
    f = MIN( MAX( State_Chm%GCMAM(3)%fss(I,J,L), 0.0_fp ), 1.0_fp )
  END FUNCTION MAM_SeaSaltShare_Coarse

!------------------------------------------------------------------------------
! MAM fine-mode sea salt as Na+ + Cl-, the analogue of STD SALA.
!
! Why Na+ + Cl- and not Na+ alone or a reconstructed total mass: in the MOSAIC
! build MAM's 'seasalt' species carries Na+ ONLY (MAM4 naming heritage), with
! the chloride in a separate MAMCL species. STD SALA is a single lumped
! sea-salt species with MW_g = 31.4, and since NaCl is 58.44 g/mol, SALA
! expressed as a number density is ~58.44/31.4 = 1.86 ~ 2 times the NaCl
! formula-unit count -- i.e. STD SALA already counts sea salt roughly per ION.
! Na+ + Cl- is therefore the like-for-like MAM quantity, and unlike
! MAMSSLT/SS_NA_MF it needs no hard-coded mass fraction.
!------------------------------------------------------------------------------
  FUNCTION MAM_SeaSalt_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_SSLT(1:2), I, J, L ) +                          &
        SumPos( State_Chm, id_CL  (1:2), I, J, L )
  END FUNCTION MAM_SeaSalt_Fine

!------------------------------------------------------------------------------
! MAM coarse-mode sea salt as Na+ + Cl-, the analogue of STD SALC.
!------------------------------------------------------------------------------
  FUNCTION MAM_SeaSalt_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_SSLT(3:3), I, J, L ) +                          &
        SumPos( State_Chm, id_CL  (3:3), I, J, L )
  END FUNCTION MAM_SeaSalt_Coarse

!------------------------------------------------------------------------------
! Single-ion accessors (fine = accumulation + Aitken, coarse = mode 3).
!
! Added for the cloud-pH inputs of SET_SO2 (devnotes 11.24.5), which need each
! ion on its own rather than lumped. The MAM species carry the molecular weight
! of the ion itself (Na+ 22.99, NH4+ 18.04, SO4= 96, NO3- 62, Cl- 35.45), so in
! number-density units these return ion counts directly.
!------------------------------------------------------------------------------
  FUNCTION MAM_SO4_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_SO4(1:2), I, J, L )
  END FUNCTION MAM_SO4_Fine

  FUNCTION MAM_SO4_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_SO4(3:3), I, J, L )
  END FUNCTION MAM_SO4_Coarse

  FUNCTION MAM_NH4_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_NH4(1:2), I, J, L )
  END FUNCTION MAM_NH4_Fine

  FUNCTION MAM_NH4_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_NH4(3:3), I, J, L )
  END FUNCTION MAM_NH4_Coarse

  ! Na+ alone (MAMSSLT is Na+ only in the MOSAIC build). Contrast with
  ! MAM_SeaSalt_*, which is Na+ + Cl- as the analogue of STD SALA/SALC.
  FUNCTION MAM_Na_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_SSLT(1:2), I, J, L )
  END FUNCTION MAM_Na_Fine

  FUNCTION MAM_Na_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_SSLT(3:3), I, J, L )
  END FUNCTION MAM_Na_Coarse

  FUNCTION MAM_Cl_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_CL(1:2), I, J, L )
  END FUNCTION MAM_Cl_Fine

  FUNCTION MAM_Cl_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_CL(3:3), I, J, L )
  END FUNCTION MAM_Cl_Coarse

!------------------------------------------------------------------------------
! MAM coarse sea salt as a MASS-like quantity: sum over Na+ and Cl- of
! Conc * MW_g, i.e. [Conc units] x [g/mol]. Divide by AIRMW (and apply the
! usual CVF/AD/AIRVOL factors) to get kg/m3. Replaces STD SALC * MW_SALC where
! a sea-salt MASS is needed (fullchem_HetDropChem coarse number, 11.24.6).
!------------------------------------------------------------------------------
  FUNCTION MAM_SeaSaltMW_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = 0.0_fp
    IF ( id_SSLT(3) > 0 ) c = c + MAX( State_Chm%Species(id_SSLT(3))%Conc(I,J,L), 0.0_fp ) &
                                * State_Chm%SpcData(id_SSLT(3))%Info%MW_g
    IF ( id_CL(3)   > 0 ) c = c + MAX( State_Chm%Species(id_CL(3))%Conc(I,J,L),   0.0_fp ) &
                                * State_Chm%SpcData(id_CL(3))%Info%MW_g
  END FUNCTION MAM_SeaSaltMW_Coarse

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.22): MOSAIC Ca2+ (MAMCA, MW 40.08), fine / coarse, as
! ion counts like the other single-ion accessors. Cloud-pH divalent cation
! (SET_SO2 TDCA) in place of the STD-dust Ca+Mg estimate. MAMCA holds dust Ca
! and, when emitted (HEMCO 5012 SSCamf), the sea-salt alkalinity carrier.
!------------------------------------------------------------------------------
  FUNCTION MAM_Ca_Fine( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_CA(1:2), I, J, L )
  END FUNCTION MAM_Ca_Fine

  FUNCTION MAM_Ca_Coarse( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumPos( State_Chm, id_CA(3:3), I, J, L )
  END FUNCTION MAM_Ca_Coarse

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.22): total MAM dust, all modes, as a MASS-like quantity
! ([Conc units] x [g/mol], see SumMass). Reconstructed from the conserved
! "other inorganic" part MAMDUST alone, divided by its emitted mass fraction
! (HEMCO 5021-5029 OIM/Ca/CO3 = 0.95/0.02/0.03, as DST_OIM_MF in mam_driv_mod):
! CO3 is titrated by acid uptake and MAMCA may also carry sea-salt Ca, so
! neither is a clean dust tracer. Replaces STD DSTbin1-7 mass in SET_SO2.
!------------------------------------------------------------------------------
  FUNCTION MAM_DustMW( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    REAL(fp), PARAMETER        :: DST_OIM_MF = 0.95_fp
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumMass( State_Chm, id_DST(1:3), I, J, L ) / DST_OIM_MF
  END FUNCTION MAM_DustMW

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.22): MAM sea salt (Na+ + Cl-), all modes, MASS-like
! (see SumMass). Replaces STD (SALA+SALC) mass in SET_SO2.
!------------------------------------------------------------------------------
  FUNCTION MAM_SeaSaltMW( State_Chm, I, J, L ) RESULT( c )
    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: I, J, L
    REAL(fp)                   :: c
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    c = SumMass( State_Chm, id_SSLT(1:3), I, J, L )                           &
      + SumMass( State_Chm, id_CL  (1:3), I, J, L )
  END FUNCTION MAM_SeaSaltMW

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.23): cloud-borne ion sums over modes 1-3 for the cloud
! pH (box means, ion counts in Conc units); Ca is 0 if MAMCBCA is not carried.
!------------------------------------------------------------------------------
  SUBROUTINE MAM_CB_Ions( State_Chm, I, J, L, so4, nh4, no3, na, cl, ca )
    TYPE(ChmState),     INTENT(IN)  :: State_Chm
    INTEGER,            INTENT(IN)  :: I, J, L
    REAL(fp),           INTENT(OUT) :: so4, nh4, no3, na, cl, ca
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    so4 = SumPos( State_Chm, id_CBSO4 , I, J, L )
    nh4 = SumPos( State_Chm, id_CBNH4 , I, J, L )
    no3 = SumPos( State_Chm, id_CBNO3 , I, J, L )
    na  = SumPos( State_Chm, id_CBSSLT, I, J, L )
    cl  = SumPos( State_Chm, id_CBCL  , I, J, L )
    ca  = SumPos( State_Chm, id_CBCA  , I, J, L )
  END SUBROUTINE MAM_CB_Ions

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.28): sea-salt alkalinity from MOSAIC carbonate.
! MAM_SSAlk: for grp = 1 (fine, modes 1-2) or 2 (coarse, mode 3) returns
!   alk  = 2 CO3 x share   [equivalents, in Conc units x 1 eq/ion]
!   falk = alk / (ssA0Na x Na), in [0,1]: fraction of the emitted sea-salt
!          alkalinity still present, the MAM analogue of STD SALAAL/SALA
! CO3 is MOSAIC CaCO3 (form_caco3: leftover Ca after all anions), shared by
! dust and sea-salt Ca in one internally mixed mode; share = sea-salt Ca
! (ssCaNa x Na, Na conserved) / total Ca, i.e. carbonate apportioned by Ca
! source (both are titrated together by MOSAIC). Pure, thread-safe.
!------------------------------------------------------------------------------
  ! FAB (devnotes 11.29): &mamdep_input parameters (see actSs2Conv)
  FUNCTION MAM_ActSs2Conv() RESULT( v )
    REAL(fp) :: v
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    v = actSs2Conv
  END FUNCTION MAM_ActSs2Conv

  FUNCTION MAM_ActSs2CB() RESULT( v )
    REAL(fp) :: v
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    v = actSs2CB
  END FUNCTION MAM_ActSs2CB

  FUNCTION MAM_ActFiMax() RESULT( v )
    REAL(fp) :: v
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    v = actFiMax
  END FUNCTION MAM_ActFiMax

  FUNCTION MAM_CBVdFog() RESULT( v )
    REAL(fp) :: v
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    v = cbVdFog
  END FUNCTION MAM_CBVdFog

  ! FAB (devnotes 11.29): &mamphot_input factors (see jNitFine)
  FUNCTION MAM_JNitFine() RESULT( v )
    REAL(fp) :: v
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    v = jNitFine
  END FUNCTION MAM_JNitFine

  FUNCTION MAM_JNitsSS() RESULT( v )
    REAL(fp) :: v
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    v = jNitsSS
  END FUNCTION MAM_JNitsSS

  FUNCTION MAM_JNitsDust() RESULT( v )
    REAL(fp) :: v
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    v = jNitsDust
  END FUNCTION MAM_JNitsDust

  ! FAB (2026-11-02): ln(sigma_g) of the MAM modes, set in MAM_INIT from
  ! alnsg_amode (modal_aero_data is not visible from Headers/)
  SUBROUTINE MAM_Set_ActLnSg( lnsg )
    REAL(fp), INTENT(IN) :: lnsg(:)
    INTEGER              :: n
    n = MIN( SIZE( lnsg ), SIZE( actLnSg ) )
    actLnSg(1:n) = lnsg(1:n)
  END SUBROUTINE MAM_Set_ActLnSg

  ! FAB (2026-11-02): kappa-Koehler activated fraction of mode m at fixed
  ! supersaturation, Ss2 = (ln S)^2, A3_x4 = 4 A^3 [m3], rn = number-median
  ! dry radius [m]. Critical dry diameter Dc^3 = 4A^3 / (27 kappa (ln S)^2).
  ! Lognormal fraction above Dc (hardwired 11.29; the former (Dgn/Dc)^3 ramp,
  ! applied to mass and number alike, is kept only as a guard for a mode
  ! index outside 1-4):
  !     fn = 0.5 erfc( ln(Dc/Dgn) / (sqrt2 ln sg) )
  !     fm = 0.5 erfc( ln(Dc/Dgn) / (sqrt2 ln sg) - 3 ln sg / sqrt2 )
  FUNCTION MAM_ActFrac( m, kappa, rn, Ss2, A3_x4, isNum ) RESULT( f )
    INTEGER,  INTENT(IN) :: m
    REAL(fp), INTENT(IN) :: kappa, rn, Ss2, A3_x4
    LOGICAL,  INTENT(IN) :: isNum
    REAL(fp)             :: f
    REAL(fp)             :: lnsg, Dgn, Dc, x

    IF ( m < 1 .OR. m > SIZE( actLnSg ) ) THEN
       f = MIN( 1.0_fp, kappa * 27.0_fp * ( 2.0_fp * rn )**3 * Ss2 / A3_x4 )
       RETURN
    ENDIF
    lnsg = actLnSg(m)
    Dgn  = 2.0_fp * rn
    IF ( kappa <= 0.0_fp .OR. Dgn <= 0.0_fp ) THEN
       f = 0.0_fp
       RETURN
    ENDIF
    Dc = ( A3_x4 / ( 27.0_fp * kappa * Ss2 ) )**( 1.0_fp / 3.0_fp )
    IF ( lnsg <= 0.0_fp ) THEN
       f = MERGE( 1.0_fp, 0.0_fp, Dgn >= Dc )
       RETURN
    ENDIF
    x = LOG( Dc / Dgn ) / ( SQRT( 2.0_fp ) * lnsg )
    IF ( .NOT. isNum ) x = x - 3.0_fp * lnsg / SQRT( 2.0_fp )
    f = 0.5_fp * ERFC( x )
  END FUNCTION MAM_ActFrac

  SUBROUTINE MAM_SSAlk( State_Chm, I, J, L, grp, alk, falk )
    TYPE(ChmState), INTENT(IN)  :: State_Chm
    INTEGER,        INTENT(IN)  :: I, J, L, grp
    REAL(fp),       INTENT(OUT) :: alk, falk
    INTEGER                     :: m1, m2
    REAL(fp)                    :: na, ca, co3, share
    IF ( .NOT. isReady ) CALL MAM_Init_Access()
    alk  = 0.0_fp
    falk = 0.0_fp
    IF ( grp == 1 ) THEN
       m1 = 1 ; m2 = 2
    ELSE
       m1 = 3 ; m2 = 3
    ENDIF
    na  = SumPos( State_Chm, id_SSLT(m1:m2), I, J, L )
    ca  = SumPos( State_Chm, id_CA  (m1:m2), I, J, L )
    co3 = SumPos( State_Chm, id_CO3 (m1:m2), I, J, L )
    IF ( na <= 0.0_fp .OR. ca <= 0.0_fp .OR. co3 <= 0.0_fp ) RETURN
    share = MIN( ssCaNa * na / ca, 1.0_fp )
    alk   = 2.0_fp * co3 * share
    falk  = MIN( alk / ( ssA0Na * na ), 1.0_fp )
  END SUBROUTINE MAM_SSAlk

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.25): cloud-water uptake store. MAM_Init_CldUptake
! allocates it (MAM_INIT, before any SET_SO2). SET_SO2 writes the in-cloud
! gas-phase fractions at its cloud pH (MAM_Set_CldGasFrac, ok=.FALSE. clears
! the cell); mam_driv consumes them (MAM_Get_CldGasFrac) and records where it
! transferred (MAM_Set_CldUptkDone), for wetscav (MAM_CldUptkDone).
!------------------------------------------------------------------------------
  SUBROUTINE MAM_Init_CldUptake( NX, NY, NZ )
    INTEGER, INTENT(IN) :: NX, NY, NZ
    IF ( ALLOCATED( cldGasFrac ) ) RETURN
    ALLOCATE( cldGasFrac( NX, NY, NZ, 3 ), cldUptkMask( NX, NY, NZ ) )
    cldGasFrac  = -1.0_fp
    cldUptkMask = .FALSE.
  END SUBROUTINE MAM_Init_CldUptake

  SUBROUTINE MAM_Set_CldGasFrac( I, J, L, ok, xnh3, xhno3, xhcl )
    INTEGER,            INTENT(IN) :: I, J, L
    LOGICAL,            INTENT(IN) :: ok
    REAL(fp), OPTIONAL, INTENT(IN) :: xnh3, xhno3, xhcl
    IF ( .NOT. ALLOCATED( cldGasFrac ) ) RETURN
    IF ( ok ) THEN
       cldGasFrac(I,J,L,1) = xnh3
       cldGasFrac(I,J,L,2) = xhno3
       cldGasFrac(I,J,L,3) = xhcl
    ELSE
       cldGasFrac(I,J,L,:) = -1.0_fp
    ENDIF
  END SUBROUTINE MAM_Set_CldGasFrac

  ! Returns the stored fractions and clears them (one use per chemistry step)
  SUBROUTINE MAM_Get_CldGasFrac( I, J, L, ok, xg )
    INTEGER,  INTENT(IN)  :: I, J, L
    LOGICAL,  INTENT(OUT) :: ok
    REAL(fp), INTENT(OUT) :: xg(3)
    xg = -1.0_fp
    ok = .FALSE.
    IF ( .NOT. ALLOCATED( cldGasFrac ) ) RETURN
    xg = cldGasFrac(I,J,L,:)
    ok = ALL( xg >= 0.0_fp )
    cldGasFrac(I,J,L,:) = -1.0_fp
  END SUBROUTINE MAM_Get_CldGasFrac

  SUBROUTINE MAM_Set_CldUptkDone( I, J, L, done )
    INTEGER, INTENT(IN) :: I, J, L
    LOGICAL, INTENT(IN) :: done
    IF ( ALLOCATED( cldUptkMask ) ) cldUptkMask(I,J,L) = done
  END SUBROUTINE MAM_Set_CldUptkDone

  FUNCTION MAM_CldUptkDone( I, J, L ) RESULT( done )
    INTEGER, INTENT(IN) :: I, J, L
    LOGICAL             :: done
    done = .FALSE.
    IF ( ALLOCATED( cldUptkMask ) ) done = cldUptkMask(I,J,L)
  END FUNCTION MAM_CldUptkDone

!------------------------------------------------------------------------------
! Sum of Conc * MW_g of the non-negative concentrations of ids(:), i.e. a
! MASS-like quantity in [Conc units] x [g/mol].
!------------------------------------------------------------------------------
  FUNCTION SumMass( State_Chm, ids, I, J, L ) RESULT( c )

    TYPE(ChmState), INTENT(IN) :: State_Chm
    INTEGER,        INTENT(IN) :: ids(:), I, J, L
    REAL(fp)                   :: c
    INTEGER                    :: k

    c = 0.0_fp
    DO k = 1, SIZE( ids )
       IF ( ids(k) <= 0 ) CYCLE
       c = c + MAX( State_Chm%Species(ids(k))%Conc(I,J,L), 0.0_fp )          &
             * State_Chm%SpcData(ids(k))%Info%MW_g
    END DO

  END FUNCTION SumMass

!------------------------------------------------------------------------------
! MAM interstitial aerosol regrouped into the aerosol types of Cloud-J's
! AERSP input (FAB 2026-09-28, devnotes 11.25.8). Cloud-J (cldj_interface_mod)
! otherwise builds AERSP from State_Chm%AerMass / SOILDUST, i.e. from the STD
! aerosol tracers, so photolysis never saw MAM aerosol: MAM_OPT_to_PHOTOL fills
! ODAER, which only the (disabled) Fast-JX path reads.
!
! Returns MASS-like sums, [Conc units] x [g/mol] (see SumMass); the caller
! converts to kg/m3. Cloud-borne aerosol is excluded (it is inside droplets;
! Cloud-J treats clouds separately). Mode 1 = accumulation, 2 = Aitken,
! 3 = coarse, 4 = primary carbon.
!
!   sna       SO4 + NH4 + NO3, modes 1-2        (Cloud-J sulfate type)
!   sala      Na + Cl, modes 1-2                (fine sea salt)
!   salc      Na + Cl + SO4 + NH4 + NO3, mode 3 (coarse sea salt; coarse
!             inorganics sit on sea salt or dust, lumped with sea salt here)
!   bcpi/bcpo BC modes 1,3 / mode 4             (hydrophilic / hydrophobic)
!   ocpi      POM 1,3 + SOA 1-3 + MOM 1-3       (hydrophilic OM, grows with RH)
!   ocpo      POM 4 + MOM 4                     (hydrophobic OM)
!   dust(7)   dust + Ca + CO3 of modes 1-2 and of mode 3, each spread over
!             the 7 Cloud-J dust bins with the mode's dry lognormal
!
! Dust bins: radius edges 0.2, 0.325, 0.6, 1.15, 2.0, 3.25 um, the ones
! GEOS-Chem uses to map TOMAS dust onto SOILDUST (aerosol_mod RDAER). Each
! mode's lognormal is given by its dry volume-median radius rv and its
! number-median radius rn (ln(rv/rn) = 3 ln^2 sigma). If the radii are not
! usable, fine dust goes to bin 3 (0.4 um) and coarse dust to bin 6 (2.5 um).
!------------------------------------------------------------------------------
  SUBROUTINE MAM_PhotAer( State_Chm, I, J, L, rv1, rn1, rv3, rn3,           &
                          sna, sala, salc, bcpi, bcpo, ocpi, ocpo, dust )

    TYPE(ChmState), INTENT(IN)  :: State_Chm
    INTEGER,        INTENT(IN)  :: I, J, L
    REAL(fp),       INTENT(IN)  :: rv1, rn1   ! accumulation dry radii [m]
    REAL(fp),       INTENT(IN)  :: rv3, rn3   ! coarse dry radii [m]
    REAL(fp),       INTENT(OUT) :: sna, sala, salc, bcpi, bcpo, ocpi, ocpo
    REAL(fp),       INTENT(OUT) :: dust(7)

    REAL(fp) :: fine, crs, frac(7)

    IF ( .NOT. isReady ) CALL MAM_Init_Access()

    sna  = SumMass( State_Chm, id_SO4(1:2), I, J, L )                         &
         + SumMass( State_Chm, id_NH4(1:2), I, J, L )                         &
         + SumMass( State_Chm, id_NO3(1:2), I, J, L )
    sala = SumMass( State_Chm, id_SSLT(1:2), I, J, L )                        &
         + SumMass( State_Chm, id_CL  (1:2), I, J, L )
    salc = SumMass( State_Chm, id_SSLT(3:3), I, J, L )                        &
         + SumMass( State_Chm, id_CL  (3:3), I, J, L )                        &
         + SumMass( State_Chm, id_SO4 (3:3), I, J, L )                        &
         + SumMass( State_Chm, id_NH4 (3:3), I, J, L )                        &
         + SumMass( State_Chm, id_NO3 (3:3), I, J, L )
    bcpi = SumMass( State_Chm, id_BC(1:3), I, J, L )
    bcpo = SumMass( State_Chm, id_BC(4:4), I, J, L )
    ocpi = SumMass( State_Chm, id_POM(1:3), I, J, L )                         &
         + SumMass( State_Chm, id_SOA(1:3), I, J, L )                         &
         + SumMass( State_Chm, id_MOM(1:3), I, J, L )
    ocpo = SumMass( State_Chm, id_POM(4:4), I, J, L )                         &
         + SumMass( State_Chm, id_MOM(4:4), I, J, L )

    fine = SumMass( State_Chm, id_DST(1:2), I, J, L )                         &
         + SumMass( State_Chm, id_CA (1:2), I, J, L )                         &
         + SumMass( State_Chm, id_CO3(1:2), I, J, L )
    crs  = SumMass( State_Chm, id_DST(3:3), I, J, L )                         &
         + SumMass( State_Chm, id_CO3(3:3), I, J, L )                         &
         + SumMass( State_Chm, id_CA (3:3), I, J, L )

    CALL DustBinFrac( rv1, rn1, 3, frac )
    dust = fine * frac
    CALL DustBinFrac( rv3, rn3, 6, frac )
    dust = dust + crs * frac

  END SUBROUTINE MAM_PhotAer

!------------------------------------------------------------------------------
! Mass fraction of a dry lognormal mode (volume-median radius rv, number-
! median radius rn, both [m]) in each of the 7 Cloud-J dust bins. Falls back
! to putting everything in bin kdef if the radii are not usable.
!------------------------------------------------------------------------------
  SUBROUTINE DustBinFrac( rv, rn, kdef, frac )

    REAL(fp), INTENT(IN)  :: rv, rn
    INTEGER,  INTENT(IN)  :: kdef
    REAL(fp), INTENT(OUT) :: frac(7)

    REAL(fp), PARAMETER :: edge(6) = (/ 0.2e-6_fp,  0.325e-6_fp, 0.6e-6_fp,  &
                                        1.15e-6_fp, 2.0e-6_fp,   3.25e-6_fp /)
    REAL(fp) :: lnsg, cdf(0:7)
    INTEGER  :: k

    frac = 0.0_fp
    IF ( rv > 0.0_fp .AND. rn > 0.0_fp .AND. rv > rn ) THEN
       lnsg = SQRT( LOG( rv / rn ) / 3.0_fp )
    ELSE
       lnsg = 0.0_fp
    ENDIF
    IF ( lnsg < 0.05_fp .OR. lnsg > 1.5_fp ) THEN
       frac(kdef) = 1.0_fp
       RETURN
    ENDIF

    cdf(0) = 0.0_fp
    cdf(7) = 1.0_fp
    DO k = 1, 6
       cdf(k) = 0.5_fp * ( 1.0_fp + ERF( LOG( edge(k) / rv )                  &
                                         / ( SQRT( 2.0_fp ) * lnsg ) ) )
    END DO
    DO k = 1, 7
       frac(k) = MAX( cdf(k) - cdf(k-1), 0.0_fp )
    END DO

  END SUBROUTINE DustBinFrac

END MODULE Mam_Gc_Access_Mod
