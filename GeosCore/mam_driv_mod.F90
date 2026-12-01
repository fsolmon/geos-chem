! FAB think about ifdef
!#ifdef  MAM
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: apm_driv_mod
!
! !DESCRIPTION: Module APM\_DRIV\_MOD contains variables and routines to drive
!  the Advanced Particle Microphysics (APM) model.  It serves as the
!  interface between APM module and the 3D model.
!\\
!\\
! !INTERFACE:
!
MODULE MAM_DRIV_MOD

USE precision_mod, only :r8 => f8, fp, f8  
USE physics_buffer, only: physics_buffer_desc
USE physics_types, only : physics_state, physics_ptend
USE mam_utils, only : masterproc, pcols, pver, l_h2so4g, l_soag, l_hno3g, l_hclg, l_nh3g
USE constituents, only : pcnst
use radconstants, only : nswbands, nlwbands
!
IMPLICIT NONE

PRIVATE

!PUBLIC MEMBER FUNCTIONS:

PUBLIC :: MAM_DRIV, MAM_INIT, MAM_APPLY_RAINOUT_EFF, MAM_OPT_to_RRTMG, MAM_ACTIVATE_EVAP, &
          MAM_OPT_to_PHOTOL, MAM_to_HETRATES,                                          &
          MAM_KPP_Shadow_In, MAM_KPP_Shadow_Out,  &  !FAB Step 3
          MAM_KPP_Shadow_Started                     !FAB 11.25.30

! !REMARKS:
!  The MAM model was designed and developed for implementation into GEOS-Chem
!
!
!EOP
!------------------------------------------------------------------------------
!BOC
!PUBLIC DATA


! sulf production rate calculates in   
! perhaps use AeroMass state variables 
REAL(fp), pointer, public :: PSO4AQ_RATE(:,:,:) ! Cld chem sulfate prod rate [kg s-1]
! FAB (MAM-decouple-std, Step 2b): SO4 from SO2+O3 in alkaline sea-salt water
! (KPP K_MT(1) fine, K_MT(4) coarse), set in fullchem_mod.F90 after KPP.
! [kg SO4 box-1 per chemistry step]; 4th dim: 1 = fine, 2 = coarse
REAL(fp), pointer, public :: PSO4SS_RATE(:,:,:,:)
REAL(fp), pointer, public :: H2SO4_RATE(:,:,:) ! H2SO4 prod rate [kg s-1]
!
! FAB: sea-salt Na and primary SO4 mass fractions = 'MAM SSA Na mass fraction'
! and 'MAM SSA SO4 mass fraction' in HEMCO_Config.rc (hcox_seasalt_mod.F90
! defaults). Used by MAM_to_HETRATES and MAM_COLDSTART_FROM_GC. KEEP IN SYNC
! if those HEMCO options change.
REAL(fp), PARAMETER :: SS_NA_MF  = 0.385_fp
REAL(fp), PARAMETER :: SS_SO4_MF = 0.077_fp
!
! FAB: extent of the MAM cold start (MAM_COLDSTART_FROM_GC).
!   .TRUE.  -- stratospheric boxes start EMPTY: UCX owns SO4/NIT aloft and MAM
!     holds nothing there. This is the setting on this branch, and it is the
!     one consistent with the gates below.
!   .FALSE. -- fill every box from the GC restart tracers, stratosphere
!     included (the baseline-tree setting).
!
! IMPORTANT -- this flag does NOT switch MOSAIC on or off. On this branch the
! gates are UNCONDITIONAL and do not read it:
!   #18  MOSAIC gas-aerosol exchange, nucleation and renaming off aloft
!        (lstrat_in into modal_aero_amicphys_intr; PH2SO4/PSO4AQ/PSO4SS masked)
!   #19  MAM SNA dropped from MAM_to_HETRATES aloft
!   #20  MAM OD dropped from MAM_OPT_to_PHOTOL aloft
!   #21  UCX SLA/PSC own the RRTMG slots aloft
! MAM is therefore chemically and optically invisible above the tropopause
! whatever this flag says; the flag decides only whether MAM's stratosphere
! starts empty or as a copy of the GC restart.
!
! In the BASELINE tree the same flag is .FALSE. and the name is apt there,
! because baseline has no gates at all: MAM runs everywhere, so it must also
! be initialised everywhere. Here the two questions are separate.
!
! Set .TRUE. so that "UCX owns the stratosphere" is a self-consistent
! configuration end to end -- no inert MAM strat aerosol that would become a
! spurious tropospheric source on descent (the mirror of register #25).
! devnotes 11.18.2.
LOGICAL,  PARAMETER :: MAM_STRAT_GATE = .TRUE.
!

TYPE(physics_buffer_desc), pointer :: pbuf(:)
TYPE(physics_state) :: physta
TYPE(physics_ptend) :: ptend

! define a specific type to handle MAM/GC prognostic species information.
! it is a bit similar to State_Chm%SpcData(N)%Info
! Convenient for communication between MAM and GC worlds for instance 
! Potentially it could live as a specific subtype of chem_state ? just an idea..
! Perhaps this type should also be declared in Headers for consistency with GC ? 

TYPE, public ::  mamspec ! 
  INTEGER :: gcind  ! sp index relative to Spc ( GC chemstate species )
  INTEGER :: mamind ! sp index relative to both q and qqcw MAM states 
  INTEGER :: modID  ! MAM mode index to which this sp belongs (also used to point to chemstate%GCMAM(mode)%xx)
  LOGICAL :: isnum  ! True if number concentration vs mass concentration
  LOGICAL :: iscb
  CHARACTER* 12  :: name !GC species name for MAM tracers ( ABSOLUTLY must be consistent with speciesdat.yml)  
  CHARACTER* 12  :: namecb !GC species name for MAM cloudborne sp ( ABSOLUTLY must be consistent with speciesdat.yml)
END TYPE mamspec

TYPE(mamspec), pointer :: mamgc(:)

INTEGER nmamgc ! number of GC advected MAM tracers

! FAB (MAM-decouple-std, Steps 3/3b): GC species indices (Ind_, set in
! MAM_INIT; -1 if not carried) of the INTERSTITIAL MAM Cl- and NO3- tracers
! used to shadow the KPP SALACL/SALCCL and NIT/NITs. MAM4 modes: 1 =
! accumulation, 2 = Aitken, 3 = coarse. Shadowing is active only if the
! accumulation and coarse tracers exist. Tropospheric boxes only: in the
! stratosphere STD NIT is the UCX NAT/PSC nitrate reservoir (ucx_mod.F90).
INTEGER :: id_MAMCL1  = -1, id_MAMCL2  = -1, id_MAMCL3  = -1
INTEGER :: id_MAMNO31 = -1, id_MAMNO32 = -1, id_MAMNO33 = -1
! FAB (devnotes 11.25.31): cloud-borne Cl-, which shares the KPP SALACL/SALCCL
! loss when the cloud halides read the cloud-borne pool (mam_cldchem_halide_cb)
INTEGER :: id_MAMCBCL1 = -1, id_MAMCBCL2 = -1, id_MAMCBCL3 = -1
LOGICAL :: lshadow_cl  = .FALSE.
LOGICAL :: lshadow_no3 = .FALSE.
! FAB (devnotes 11.25.30): GC indices of the shadowed STD tracers and of the
! gases that receive stratospheric NIT/NITs entering the troposphere.
! shadowStarted = F until the first chemistry step has completed (the restart
! STD tracers are real STD values already used by the MAM cold start).
INTEGER :: id_NIT_s = -1, id_NITs_s = -1, id_SALACL_s = -1, id_SALCCL_s = -1
INTEGER :: id_SO4s_s = -1   ! FAB (devnotes 11.34.5): KPP product SO4s, zeroed after KPP
LOGICAL :: shadowStarted = .FALSE.
! FAB (devnotes 11.27): halide passengers Br-/I- in MAM modes 1 (fine) and 3
! (coarse), interstitial + cloud-borne, shadowing the KPP BrSALA/BrSALC and
! ISALA/ISALC (always on, hardwired devnotes 11.31; former switch mam_halide_passenger).
INTEGER :: id_MAMBR1 = -1, id_MAMBR3 = -1, id_MAMI1 = -1, id_MAMI3 = -1
INTEGER :: id_MAMCBBR1 = -1, id_MAMCBBR3 = -1, id_MAMCBI1 = -1, id_MAMCBI3 = -1
INTEGER :: id_BrSALA_s = -1, id_BrSALC_s = -1, id_ISALA_s = -1, id_ISALC_s = -1
! MAM q index of the passengers per mode (-1 = mode does not carry it), for
! the GCMAM container fill (set in MAM_INIT)
INTEGER :: lptr_br_gc(4) = -1, lptr_i_gc(4) = -1


    INTEGER:: loffset, lchnk

    REAL(r8) :: deltat
    INTEGER, save  :: mamstep ! number of elapsed mam call since first call
    LOGICAL, save  :: lfirstcall
    LOGICAL, save  :: is_cbsim

    ! Interstitial-to-CB partner index: cb_partner(s) = index in mamgc of the
    ! CB species with same (mamind, modId) as interstitial species s; -1 if none.
    INTEGER, ALLOCATABLE, SAVE :: cb_partner(:)
    ! Cloud fraction from previous MAM_DRIV call, for activation/evaporation tendency.
    REAL(fp), ALLOCATABLE, SAVE :: CLDF_prev(:,:,:)

CONTAINS
!EOC
!------------------------------------------------------------------------------
!                  GEOS-/Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: mam_driv
!
! !DESCRIPTION: Subroutine MAM\_DRIV is the interface between MAM and
!  the GEOS-Chem model.
!\\
!\\
! !INTERFACE:
!

SUBROUTINE MAM_DRIV( Input_Opt,  State_Chm, State_Diag, &
                       State_Grid, State_Met, RC )
!
! !USES:
!
    USE Input_Opt_Mod,  ONLY : OptInput
    USE Species_Mod,    ONLY : SpcConc
    USE State_Met_Mod,  ONLY : MetState
    USE State_Chm_Mod,  ONLY : ChmState
    USE State_Chm_Mod,  ONLY : Ind_
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Diag_Mod, ONLY : DgnState
    USE UnitConv_Mod,   ONLY : Check_Units 

    USE mam_utils, only: begchunk, endrun,  mdo_coldstart, & 
                         mdo_gaschem, mdo_cloudchem,  mdo_gasaerexch,mdo_rename,          &
                         mdo_newnuc,  mdo_coag           
    USE chem_mods, only: adv_mass, gas_pcnst, imozart
    USE physconst, only: mwdry, rga
    USE modal_aero_data, only: numptr_amode, lptr_so4_a_amode, &
                               lptr_bc_a_amode, lptr_nacl_a_amode,&
                               lptr_pom_a_amode, lptr_soa_a_amode,&
                               lptr_dust_a_amode, lptr_so4_cw_amode,&
                               lptr_nh4_a_amode,lptr_no3_a_amode,&
                               lptr_ca_a_amode,lptr_cl_a_amode,&
                               lptr_co3_a_amode,lptr_mom_a_amode,   &
                               modeptr_accum, modeptr_aitken,alnsg_amode, voltonumb_amode, &
                               ntot_amode, modeptr_coarse
    USE modal_aero_initialize_data, only: MAM_cold_start
    USE modal_aero_calcsize, only: modal_aero_calcsize_sub
    USE modal_aero_wateruptake, only: modal_aero_wateruptake_dr, &
                                      load_pbuf, unload_pbuf
    USE modal_aero_amicphys, only: modal_aero_amicphys_intr
    use mam_opt , only : mam_aero_sw,mam_aero_lw, mamoptdiag
    !
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt   ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid  ! Grid State object
    TYPE(MetState), INTENT(IN)    :: State_Met   ! Meteorology State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag  ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC          ! Success or failure?
!
! !REVISION HISTORY:
!EOP
!------------------------------------------------------------------------------
!BOC
!
!
! !LOCAL VARIABLES:
!
    INTEGER :: I,J,L,S,l2,K,N,M,SIZENUM,MDAY

    ! Make a pointer to the tracer array
    TYPE(SpcConc), POINTER :: Spc(:)

! !LOCAL VARIABLES:
!
      REAL(r8) :: vmr(pcols,pver,gas_pcnst)     ! gas & aerosol volume mixing ratios
      REAL(r8) :: vmrcw(pcols,pver,gas_pcnst)   ! gas & aerosol cloud-borne volume mixing ratios
      REAL(r8) :: vmr_svaa(pcols,pver,gas_pcnst) ! temp save before gas chem
      REAL(r8) :: vmr_svbb(pcols,pver,gas_pcnst) ! temp save before cloud chem
      REAL(r8) :: vmrcw_svbb(pcols,pver,gas_pcnst)!temp save before cloud chem 
      REAL(r8) :: aircon(pcols,pver) !  air concentration (kmol/m3)

      !-----FAB  this mode avg local variables could be perhaps suppressed since mamoptdiag carries the information--- 
      real(r8)  :: tauxar(pcols,pver,nswbands)  ! aerosol extinction optical depth
      real(r8)  :: wa(pcols,pver,nswbands)      ! aerosol single scattering albedo * tau
      real(r8)  :: ga(pcols,pver,nswbands)      ! aerosol asymmetry parameter * wa
      real(r8)  :: fa(pcols,pver,nswbands)      ! aerosol forward scattered fraction * ga
      real(r8) :: taux_lw(pcols,pver,nlwbands)
      real(r8) :: hplus_aer_out(pcols,pver,ntot_amode)
      real(r8) :: relhum_loc(pcols,pver)   ! clear-sky RH for wateruptake
      real(r8) :: pso4ss(pcols,pver,2)     ! FAB Step 2b: sea-salt aq. SO4 [kg/kg per step]
      logical  :: lstrat(pcols,pver)       ! FAB strat gate: State_Met%InStratMeso
      !-------------
      INTEGER :: latndx(pcols),lonndx(pcols)  ! required by amicphys interface
!--------------------------------------------------------------------------


    IF ( lfirstcall ) then
           mamstep = 1
    ELSE 
           mamstep =mamstep+1
    END IF        
    ! Point to Spc
    Spc => State_Chm%Species


    latndx(:) = 0
    pso4ss(:,:,:) = 0.0_r8   ! FAB Step 2b
    lonndx(:) = 0

!     if (masterproc) then

    lchnk = begchunk
    loffset = imozart -1
    ! load the mam met state   
    physta%lchnk = lchnk
    physta%ncol  = pcols
    
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX 
      n = J + (I-1)*State_Grid%NY 
      physta%t(n,L) = State_Met%T(I,J,L)
      physta%pdel(n,l) = State_Met%DELP(I,J,L) * 100.0e+0_f8 ! hPa to Pa 
      physta%pdeldry(n,l) = State_Met%DELP_DRY(I,J,L) * 100.0e+0_f8 !
      physta%pmid(n,l) = State_Met%PMID(I,J,L) * 100.0e+0_f8
      physta%cld(n,l)= State_Met%CLDF(I,J,L)
      physta%relhum(n,l)= State_Met%RH(I,J,L)/100.0e+0_f8 ! used actually for Optics for now , could replace mam calc..
      physta%qv(n,l) = State_Met%SPHU(I,J,L) * 1.0e-3_r8 ! in kg/kgair  Caution here make sure
      physta%zm(n,l) =  sum(State_Met%BXHEIGHT(I,J,1:l))- 0.5 * State_Met%BXHEIGHT(I,J,l)

      IF (L==1) physta%pblh(n) = State_Met%PBLH(I,J)

      ! first element water vapor mr (used in water )  
      physta%q(n,l,1) = physta%qv(n,l) / (1.0e+0_f8 - physta%qv(n,l))

      ! load sulf production rate and convert from Kg.s-1  to kg.kg-1.s-1 
      ! needs fullchem activated 
      physta%ph2so4(n,l) = Spc(Ind_('PH2SO4'))%Conc(I,J,L) / State_Met%AD(I,J,L)/ deltat              

      physta%paqso4(n,l) =  Spc(Ind_('PSO4AQ'))%Conc(I,J,L)  / State_Met%AD(I,J,L) /deltat

      ! FAB Step 2b: sea-salt aqueous SO4 from previous KPP call, kg -> kg/kg
      pso4ss(n,l,1) = PSO4SS_RATE(I,J,L,1) / State_Met%AD(I,J,L)
      pso4ss(n,l,2) = PSO4SS_RATE(I,J,L,2) / State_Met%AD(I,J,L)

      ! FAB (MAM-decouple-std, strat gate): stratospheric sulfate belongs to
      ! UCX (STD SO4, which gets the same KPP/sulfate_mod production), so no
      ! gas-phase H2SO4, cloud or sea-salt SO4 production is given to MAM in
      ! stratospheric boxes. The mask is also passed to amicphys (no MOSAIC
      ! exchange, nucleation or renaming there; coagulation kept).
      lstrat(n,l) = State_Met%InStratMeso(I,J,L)
      IF ( lstrat(n,l) ) THEN
         physta%ph2so4(n,l) = 0.0_r8
         physta%paqso4(n,l) = 0.0_r8
         pso4ss(n,l,:)      = 0.0_r8
      ENDIF
      ! load q gas ...
      ! the gas phase species SO2,DMS,H2O2 in q are not used/modified 
      ! if we use GC production rate for SO4 instead of MAM simple chem 
      ! ,maybe get rid of them later or consider haveing some oxidaton routines
      ! which could run dindependant of fullchem e.g. from prescribed oxidants..

    
      physta%q(n,l,l_h2so4g) = Spc(Ind_('H2SO4'))%Conc(I,J,L) / State_Met%AD(I,J,L)
      physta%q(n,l,l_soag) = Spc(Ind_('SOAP'))%Conc(I,J,L) / State_Met%AD(I,J,L) 
      ! Rq in GC standard lumped SOAP is not treated as semi_volatil but in MAM yes
      ! is this reqsonqble ? also develop options with advanced SOA scheme  
      !
      IF(l_nh3g > 0) physta%q(n,l,l_nh3g) = Spc(Ind_('NH3'))%Conc(I,J,L) / State_Met%AD(I,J,L)
      IF(l_hno3g > 0) physta%q(n,l,l_hno3g) = Spc(Ind_('HNO3'))%Conc(I,J,L) / State_Met%AD(I,J,L)
      IF(l_hclg > 0) physta%q(n,l,l_hclg) = Spc(Ind_('HCL'))%Conc(I,J,L) / State_Met%AD(I,J,L)
     END DO
     END DO
     END DO


        ! This cold start init is temporary until handling a proper GC restart file
    IF (lfirstcall ) then
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX ! 
      n = J + (I-1)*State_Grid%NY
      physta%aircon(n,l) =  State_Met%AIRDEN(I,J,L) * 0.0345e+0_f8 !Kmol/m3 
    END DO
    END DO
    END DO
    ! initialise q aerosol state (cold start) / for testing phase  

     CALL MAM_cold_start (physta)
 
     ! FAB (cold-start fix, 2026-09-18): MAM_cold_start (namelist
     ! &chem_input) put the surface composition at every level up to the
     ! model top. Overwrite the whole interstitial state from the GC tracers
     ! of the restart; vertical extent follows MAM_STRAT_GATE (module header,
     ! .TRUE. on this branch = troposphere only; see MAM_COLDSTART_FROM_GC).
     IF ( mdo_coldstart == 1 ) CALL MAM_COLDSTART_FROM_GC( State_Chm, State_Grid, State_Met )
    ENDIF


    IF (.not. lfirstcall .or. mdo_coldstart < 1) then 
     ! load q and qqcw mam state aerosol variables 
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX ! GEOS-Chem vertical grid is bottom-up
      n = J + (I-1)*State_Grid%NY         
      !number concentrations #/gridbox and convert to #/kg 
      !mass concentrations Kg/gridbox to Kg/Kg (mixing ratios) 

       IF(.not. is_cbsim) then !cloud borne state is not considered    
         DO s = 1 , nmamgc
          physta%q(n,l,mamgc(s)%mamind) = Spc(mamgc(s)%gcind)%Conc(I,J,L)/State_Met%AD(I,J,L) 
         END DO
       ELSE !cloud born and interstitial states are considered       
         DO s = 1 , nmamgc
           IF (.not. mamgc(s)%iscb ) then
             physta%q(n,l,mamgc(s)%mamind) = Spc(mamgc(s)%gcind)%Conc(I,J,L)/State_Met%AD(I,J,L) !
           ELSE
             physta%qqcw(n,l,mamgc(s)%mamind) = Spc(mamgc(s)%gcind)%Conc(I,J,L)/State_Met%AD(I,J,L) !
           END IF
         END DO  
       END IF  
    END DO
    END DO
    END DO
    END IF ! .

!FAB TEST 
  physta%qaerwat(:,:,:) = 0.
! CALCSIZE INTERFACE     
     
CALL load_pbuf( pbuf, lchnk, pcols, &
        physta%cld, physta%qqcw, physta%dgncur_a, physta%dgncur_awet,  physta%qaerwat, physta%wetdens,physta%hygro )

! call calcsize
    ptend%lq = .false.
    ptend%q = 0.0e+0_f8
    CALL modal_aero_calcsize_sub( physta, ptend, deltat, pbuf, &
         do_adjust_in=.true., do_aitacc_transfer_in=.true. )

! unload pbuf
      CALL unload_pbuf( pbuf, lchnk, pcols, &
         physta%cld, physta%qqcw, physta%dgncur_a, physta%dgncur_awet,  physta%qaerwat, physta%wetdens,physta%hygro )
! note also that the cloudborne state is supposed to be directly updated in calcsize
! (perhaps because unlinke q , qqcw is not an advected state in cesm and the tendencie does not need to be 
!  passed up ...
!  
      DO l = 1, pcnst
         IF ( .not. ptend%lq(l) ) cycle
         DO k = 1, pver
         DO i = 1, pcols 
            physta%q(i,k,l) = physta%q(i,k,l) + ptend%q(i,k,l)*deltat  
            physta%q(i,k,l) = max( physta%q(i,k,l), 0.0e+0_f8 )
         END DO
         END DO
      END DO
      
      physta%lchnk = lchnk      
      physta%ncol = pcols      




! WATER UPTAKE
     CALL load_pbuf( pbuf, lchnk, pcols, &
        physta%cld, physta%qqcw, physta%dgncur_a, physta%dgncur_awet,  physta%qaerwat, physta%wetdens, physta%hygro )
!
     ! Clear-sky RH for water uptake: RH_clear = (RH_mean - fcld) / (1 - fcld)
     do l = 1, pver
       do n = 1, pcols
         if (physta%cld(n,l) < 1.0_r8) then
           relhum_loc(n,l) = max( 0.0_r8, &
              (physta%relhum(n,l) - physta%cld(n,l)) / (1.0_r8 - physta%cld(n,l)) )
         else
           relhum_loc(n,l) = 0.0_r8
         end if
       end do
     end do
     CALL modal_aero_wateruptake_dr( physta, pbuf, deltat, mamstep, clear_rh_in = relhum_loc)
     
     CALL unload_pbuf( pbuf, lchnk, pcols, &
         physta%cld, physta%qqcw, physta%dgncur_a, physta%dgncur_awet,  physta%qaerwat, physta%wetdens,physta%hygro )

!--------------------------------------------------------------------------------
! switch from q & qqcw mass mixing ratios to volume mixing ratios  vmr and vmrcw
! only adress the gas/aerosol variables in q, qqcw 
! Rq : not all gases are modified by MAM routines so q size could be reduced  
! Rq2: the flow of unit changes could be perhaps simpler
      vmr = 0.0e+0_f8
      vmrcw = 0.0e+0_f8
      DO l = imozart, pcnst
         l2 = l - loffset
         vmr(  1:pcols,1:pver,l2) =physta%q(  1:pcols,1:pver,l)*mwdry/adv_mass(l2)
         vmrcw(1:pcols,1:pver,l2) =physta%qqcw(1:pcols,1:pver,l)*mwdry/adv_mass(l2)
      END DO
!-------------------------------
! GASCHEM interface 

!-------------------------------
! FAB (MAM-decouple-std, Step 2b): SO4 produced by SO2 + O3 in alkaline
! sea-salt aerosol water (KPP K_MT(1)/K_MT(4), diagnosed in fullchem_mod).
! Added to INTERSTITIAL SO4 (the reaction takes place in aerosol water, not
! cloud water): fine -> accumulation mode (Aitken sea-salt mass is small),
! coarse -> coarse mode. Added BEFORE amicphys so that MOSAIC re-equilibrates
! the new sulfate with the sea-salt Cl-/NO3- (acid displacement -> HCl).
! Added before vmr_svaa so it is treated as state, not as a gas/cloud-chem
! tendency. Number is unchanged (condensed mass; calcsize adjusts size).
      l2 = lptr_so4_a_amode(modeptr_accum) - loffset
      vmr(1:pcols,1:pver,l2) = vmr(1:pcols,1:pver,l2) + pso4ss(1:pcols,1:pver,1)*mwdry/adv_mass(l2)
      l2 = lptr_so4_a_amode(modeptr_coarse) - loffset
      vmr(1:pcols,1:pver,l2) = vmr(1:pcols,1:pver,l2) + pso4ss(1:pcols,1:pver,2)*mwdry/adv_mass(l2)

      vmr_svaa   = vmr  !save before gas chem , this is how the mam code proceed

      IF (mdo_gaschem > 0) then
        !
        l2 = l_h2so4g-loffset
        vmr(1:pcols,1:pver,l2) = vmr(1:pcols,1:pver,l2) + physta%ph2so4(1:pcols,1:pver)*mwdry/adv_mass(l2)*deltat
      END IF 
      vmr_svbb = vmr    ! save before cloud chem
      vmrcw_svbb = vmrcw! save before cloud chem

!CLOUDCHEM
!rq vmrcw / qcw are not advected in MAM /CESM

      IF (mdo_cloudchem > 0 .and. is_cbsim) then
        ! FAB (devnotes 11.25.26; hardwired 11.29): aqueous sulfate split
        ! over the CB modes by activated number (E3SM faqgain_so4), not all
        ! into the CB accumulation mode (former default)
        CALL MAM_CldChem_SO4ByNum( vmrcw, physta%paqso4, deltat, loffset )

        ! FAB (devnotes 11.25.25): cloud-water uptake of NH3/HNO3/HCl into
        ! the cloud-borne NH4/NO3/Cl (E3SM setsox, mosaic_aqchem_optaa > 0)
        CALL MAM_CldChem_Uptake( vmr, vmrcw, physta%cld, loffset, State_Grid )
      END IF
      
!------------------------------
  IF(.true.) then ! .and. masterproc ) then
     CALL modal_aero_amicphys_intr(               &
         mdo_gasaerexch,     mdo_rename,          &
         mdo_newnuc,         mdo_coag,            &
         lchnk,    pcols,     mamstep   ,           &
         loffset,  deltat,                        &
         latndx,   lonndx,                        &
         physta%t,   physta%pmid, physta%pdel,    &
         physta%zm,  physta%pblh,                 &
         physta%qv,  physta%cld ,                 &
         vmr,                vmrcw,               &   ! after  cloud chem
         vmr_svaa,                                &   ! before gas chem
         vmr_svbb,           vmrcw_svbb,          &   ! before cloud chem!
!         nqtendbb,           nqqcwtendbb,         &  ! ifdef cambox not enabled for now
!         dvmrdt_bb,          dvmrcwdt_bb,         &  ! in the interface maybe conssider for diag
         physta%dgncur_a,     physta%dgncur_awet,  &
         physta%wetdens,      physta%qaerwat,             &
         hplus_aer_out = hplus_aer_out,           &
         relhum_in     = physta%relhum,           &
         lstrat_in     = lstrat                    )   ! FAB: strat gate
    END IF
! vmr and vmrcw have been updated in modal_aero_amicphys_intr


! if not cb_sim, apply aqueous SO4 production after gas-aerosol exchange so it does not
! feed into condensation/renaming/nucleation (it was produced in cloud droplets,
! not in the interstitial phase)
      IF (mdo_cloudchem > 0 .and. .not. is_cbsim) then
        l2 = lptr_so4_a_amode(modeptr_accum) - loffset
        vmr(1:pcols,1:pver,l2) = vmr(1:pcols,1:pver,l2) +  &
                                 physta%paqso4(1:pcols,1:pver)*mwdry/adv_mass(l2)*deltat
      END IF

! switch back from vmr & vmrcw to q & qqcw state
!
      DO l = imozart, pcnst
         l2 = l - loffset
         physta%q(    1:pcols,1:pver,l)  = vmr(  1:pcols,1:pver,l2) * adv_mass(l2)/mwdry 
         physta%qqcw( 1:pcols,1:pver,l)  = vmrcw(1:pcols,1:pver,l2) * adv_mass(l2)/mwdry
      END DO


      
      
 ! 
! calculate optical properties 
      IF(.true.) then 
       call  mam_aero_sw(physta, tauxar, wa, ga, fa, mamoptdiag)
       call  mam_aero_lw(physta, taux_lw, mamoptdiag)      
      end if 
! Update GC/MAM species 
     DO L = 1, State_Grid%NZ
     DO J = 1, State_Grid%NY
     DO I = 1, State_Grid%NX
        n = J + (I-1)*State_Grid%NY
       
        IF (.not.is_cbsim) then ! there is no cloud borne state 
          DO s =1, nmamgc  
            Spc(mamgc(s)%gcind)%Conc(I,J,L) = physta%q(n,l,mamgc(s)%mamind) &
                                            * State_Met%AD(I,J,L)
          END DO
        ELSE  ! there is a cloud-borne state
            DO s =1, nmamgc                                  
              IF ( .not. mamgc(s)%iscb) then
                Spc(mamgc(s)%gcind)%Conc(I,J,L) = physta%q(n,l,mamgc(s)%mamind) &
                                              * State_Met%AD(I,J,L)
               ELSE ! treat cloudborne    
                 Spc(mamgc(s)%gcind)%Conc(I,J,L) = physta%qqcw(n,l,mamgc(s)%mamind) &
                      * State_Met%AD(I,J,L)
               END IF
           END DO
         END IF   
        !gas species affected by mam 
        Spc(Ind_('SOAP'))%Conc(I,J,L) = physta%q(n,l,l_soag) &
                                       * State_Met%AD(I,J,L)  

        Spc(Ind_('H2SO4'))%Conc(I,J,L) = physta%q(n,l,l_h2so4g) &
                                       * State_Met%AD(I,J,L)

        IF(l_nh3g > 0) Spc(Ind_('NH3'))%Conc(I,J,L) = physta%q(n,l,l_nh3g) &
                                       * State_Met%AD(I,J,L)

        IF(l_hno3g > 0) Spc(Ind_('HNO3'))%Conc(I,J,L) = physta%q(n,l,l_hno3g) &
                                       * State_Met%AD(I,J,L)

        IF(l_hclg > 0) Spc(Ind_('HCL'))%Conc(I,J,L) = physta%q(n,l,l_hclg) &
                                       * State_Met%AD(I,J,L)
      ENDDO
      ENDDO
      ENDDO

! fill state GCMAM chem state variables,  used in e.g. drydep  nd diags
! harmonize mamgc and GCMAM 
! try to optimize the if statements within loops

IF(1==1) THEN
      DO L = 1, State_Grid%NZ
      DO J = 1, State_Grid%NY
      DO I = 1, State_Grid%NX
        n = J + (I-1)*State_Grid%NY

      DO m= 1, size(State_Chm%GCMAM) ! loop on modes     

        State_Chm%GCMAM(m)%nudryrad(I,J,L) = 0.5e+0_f8*physta%dgncur_a(n,L,m)   

        State_Chm%GCMAM(m)%nuwetrad(I,J,L) = 0.5e+0_f8*physta%dgncur_awet(n,L,m)   

        ! volume mean geo radius
        State_Chm%GCMAM(m)%dryrad(I,J,L) = 0.5e+0_f8*physta%dgncur_a(n,L,m)     &
                                            *exp(3.0e+0_f8*(alnsg_amode(m)**2))
        State_Chm%GCMAM(m)%wetrad(I,J,L) = 0.5e+0_f8*physta%dgncur_awet(n,L,m)  &
                                            *exp(3.0e+0_f8*(alnsg_amode(m)**2))
        ! wet aer density
        State_Chm%GCMAM(m)%aerdens(I,J,L) =  physta%wetdens(n,L,m)         
       
        ! volume mean hygroscopicity 
        State_Chm%GCMAM(m)%hygro(I,J,L) =  physta%hygro(n,L,m)  

        ! aerosol water concentration
        State_Chm%GCMAM(m)%aerwat(I,J,L) =  physta%qaerwat(n,L,m)

        !modal number concentrations in #.m-3
        State_Chm%GCMAM(m)%Nu(I,J,L) =              &
                                physta%q(n,L,numptr_amode(m))*State_Met%AIRDEN(I,J,L)

        ! number-based wet surface area [cm2/cm3]
        ! SA = pi * N[#/m3] * Dgn_wet[m]^2 * exp(2*ln(sg)^2) * 1e-2 (m^-1 -> cm2/cm3)
        State_Chm%GCMAM(m)%saer(I,J,L) = acos(-1.0_f8)                       &
                                        * State_Chm%GCMAM(m)%Nu(I,J,L)        &
                                        * physta%dgncur_awet(n,L,m)**2         &
                                        * exp(2.0_f8*alnsg_amode(m)**2)        &
                                        * 1.0e-2_f8
        ! modal mass concentrations in Kg.m-3  
        IF(lptr_so4_a_amode(m) > 0 ) State_Chm%GCMAM(m)%so4(I,J,L) =              & 
                                physta%q(n,L,lptr_so4_a_amode(m))*State_Met%AIRDEN(I,J,L) 
        !  + physta%qqcw(n,L,lptr_so4_a_amode(m))*State_Met%AIRDEN(I,J,L) 
                        !  
        !FAB TEMP add the cloud borne sulf to chm state for diag // change that once 
        ! transfer from qqcw to q is properly trated !!
        ! physta%qqcw(n,L,lptr_so4_a_amode(m))*State_Met%AIRDEN(I,J,L)    

         
        IF(lptr_bc_a_amode(m) > 0 ) State_Chm%GCMAM(m)%bc(I,J,L) =              &
                                physta%q(n,L,lptr_bc_a_amode(m))*State_Met%AIRDEN(I,J,L)

        IF(lptr_pom_a_amode(m) > 0 ) State_Chm%GCMAM(m)%pom(I,J,L) =              &
                                physta%q(n,L,lptr_pom_a_amode(m))*State_Met%AIRDEN(I,J,L)
 
        IF(lptr_soa_a_amode(m) > 0 ) State_Chm%GCMAM(m)%soa(I,J,L) =              &
                                physta%q(n,L,lptr_soa_a_amode(m))*State_Met%AIRDEN(I,J,L)
        
        IF(lptr_nacl_a_amode(m) > 0 ) State_Chm%GCMAM(m)%sslt(I,J,L) =              &
                                physta%q(n,L,lptr_nacl_a_amode(m))*State_Met%AIRDEN(I,J,L)

        IF(lptr_dust_a_amode(m) > 0 ) State_Chm%GCMAM(m)%dust(I,J,L) =              &
                                physta%q(n,L,lptr_dust_a_amode(m))*State_Met%AIRDEN(I,J,L)
 
        !FAB: lptr_xxx_a_amode(m)>0 is structural (mechanism-level), but
        ! GCMAM(m)%xxx is only allocated if the species is actually advected
        ! (see GCMAM(m)%lxxx, mam_container_mod.F90) -- guard on both, else
        ! dropping a species (e.g. MAMMOM) segfaults on a null-pointer write.
        IF(lptr_nh4_a_amode(m) > 0 .AND. State_Chm%GCMAM(m)%lnh4 ) State_Chm%GCMAM(m)%nh4(I,J,L) =  &
                               physta%q(n,L,lptr_nh4_a_amode(m))*State_Met%AIRDEN(I,J,L)

        IF(lptr_no3_a_amode(m) > 0 .AND. State_Chm%GCMAM(m)%lno3 ) State_Chm%GCMAM(m)%no3(I,J,L) =  &
                               physta%q(n,L,lptr_no3_a_amode(m))*State_Met%AIRDEN(I,J,L)

        IF(lptr_ca_a_amode(m) > 0 .AND. State_Chm%GCMAM(m)%lca ) State_Chm%GCMAM(m)%ca(I,J,L) =     &
                               physta%q(n,L,lptr_ca_a_amode(m))*State_Met%AIRDEN(I,J,L)

        IF(lptr_co3_a_amode(m) > 0 .AND. State_Chm%GCMAM(m)%lco3 ) State_Chm%GCMAM(m)%co3(I,J,L) =  &
                               physta%q(n,L,lptr_co3_a_amode(m))*State_Met%AIRDEN(I,J,L)

        IF(lptr_cl_a_amode(m) > 0 .AND. State_Chm%GCMAM(m)%lcl ) State_Chm%GCMAM(m)%cl(I,J,L) =     &
                               physta%q(n,L,lptr_cl_a_amode(m))*State_Met%AIRDEN(I,J,L)

        IF(lptr_mom_a_amode(m) > 0 .AND. State_Chm%GCMAM(m)%lmom ) State_Chm%GCMAM(m)%mom(I,J,L) =  &
                               physta%q(n,L,lptr_mom_a_amode(m))*State_Met%AIRDEN(I,J,L)

        ! FAB (devnotes 11.27): halide passengers (diagnostics only)
        IF(lptr_br_gc(m) > 0 .AND. State_Chm%GCMAM(m)%lbr ) State_Chm%GCMAM(m)%br(I,J,L) =    &
                               physta%q(n,L,lptr_br_gc(m))*State_Met%AIRDEN(I,J,L)
        IF(lptr_i_gc(m)  > 0 .AND. State_Chm%GCMAM(m)%li  ) State_Chm%GCMAM(m)%i(I,J,L)  =    &
                               physta%q(n,L,lptr_i_gc(m))*State_Met%AIRDEN(I,J,L)

! optics
        State_Chm%GCMAM(m)%tauxar(I,J,L,:) = mamoptdiag(m)%tauxar(n,L,:)
        State_Chm%GCMAM(m)%ssa(I,J,L,:) = mamoptdiag(m)%ssa(n,L,:)
        State_Chm%GCMAM(m)%g(I,J,L,:) = mamoptdiag(m)%g(n,L,:)
        State_Chm%GCMAM(m)%hplus(I,J,L) = hplus_aer_out(n,L,m)
      END DO
     ENDDO
     ENDDO
     ENDDO
END IF



     ! call MAM aerosol update for gravitational settling (this call could be somewhere else )        
     CALL  MAM_SETTL( Input_Opt,  State_Chm, State_Diag, &
                          State_Grid, State_Met, RC )
   
                
!Fill out MAM diags (cf Headers/state_diag)    

    CALL Set_MAM_Diagnostic( Input_Opt, State_Chm, State_Diag, &
                                     State_Grid, State_Met, RC )

!

    ! Activation / evaporation: transfer between interstitial and CB based on
    ! CLDF tendency. On first call just snapshot CLDF, no transfer.
    IF (is_cbsim) THEN
      CALL MAM_ACTIVATE_EVAP( State_Grid, State_Met, State_Chm, Spc, lfirstcall )
    END IF

    Spc => NULL()
    IF (lfirstcall) lfirstcall = .false.


  END SUBROUTINE MAM_DRIV

!------------------------------------------------------------------------------
! !IROUTINE: MAM_CldChem_SO4ByNum
!
! FAB (devnotes 11.25.26): aqueous sulfate (PSO4AQ, kg/kg/s box mean) added
! to the cloud-borne SO4 of each mode in proportion to its activated (CB)
! number, as E3SM sox_cldaero_update does with faqgain_so4 (accumulation
! number forced >= 1e-10 so the mass always has a home). Lets activated
! Aitken particles grow in cloud, so amicphys can rename them (it sees the CB
! change through qqcw_precldchem). Same weights as MAM_CldChem_Uptake.
!------------------------------------------------------------------------------
  SUBROUTINE MAM_CldChem_SO4ByNum( vmrcw, paqso4, deltat, loffset )

    USE chem_mods,       ONLY : gas_pcnst, adv_mass
    USE physconst,       ONLY : mwdry
    USE modal_aero_data, ONLY : ntot_amode, numptrcw_amode, modeptr_accum,    &
                                lptr_so4_cw_amode

    REAL(r8), INTENT(INOUT) :: vmrcw (pcols,pver,gas_pcnst)
    REAL(r8), INTENT(IN)    :: paqso4(pcols,pver)
    REAL(r8), INTENT(IN)    :: deltat
    INTEGER,  INTENT(IN)    :: loffset

    INTEGER  :: n, L, m, l2
    REAL(r8) :: sumw, w(ntot_amode)

    DO L = 1, pver
    DO n = 1, pcols
       IF ( paqso4(n,L) <= 0.0_r8 ) CYCLE
       sumw = 0.0_r8
       DO m = 1, ntot_amode
          w(m) = 0.0_r8
          IF ( lptr_so4_cw_amode(m) <= 0 ) CYCLE
          IF ( numptrcw_amode(m) > 0 )                                       &
             w(m) = MAX( 0.0_r8, vmrcw(n,L,numptrcw_amode(m)-loffset) )
          IF ( m == modeptr_accum ) w(m) = MAX( 1.0e-10_r8, w(m) )
          sumw = sumw + w(m)
       END DO
       DO m = 1, ntot_amode
          IF ( w(m) <= 0.0_r8 ) CYCLE
          l2 = lptr_so4_cw_amode(m) - loffset
          vmrcw(n,L,l2) = vmrcw(n,L,l2) + ( w(m) / sumw )                    &
                        * paqso4(n,L) * mwdry / adv_mass(l2) * deltat
       END DO
    END DO
    END DO

  END SUBROUTINE MAM_CldChem_SO4ByNum

!------------------------------------------------------------------------------
! !IROUTINE: MAM_CldChem_Uptake
!
! FAB (devnotes 11.25.25): cloud-water uptake of NH3, HNO3 and HCl into the
! cloud-borne NH4+, NO3- and Cl- (E3SM setsox + sox_cldaero_update with
! mosaic_aqchem_optaa > 0), on the cloud-pH option-1 convention.
!
! SET_SO2 (previous chemistry step) stored, per cloudy cell, the in-cloud
! gas-phase fraction x of each total at its cloud pH, with its own Henry
! constants. Here, with the CURRENT gas g and cloud-borne c (box means,
! mol/mol) and cloud fraction FC:
!     in-cloud total   T  = g + c/FC        (gas uniform over the box)
!     equilibrium gas     x T  in the cloudy air
!     box transfer     dg = FC ( x T - g )  (< 0: uptake, > 0: release)
!     g <- g + dg ,  c <- c - dg
! which keeps g >= (1-FC) g and c >= (1-x) c, so no clipping is needed.
! Gains are spread over the CB modes by activated number (E3SM faqgain),
! losses in proportion to each mode's amount. Sulfate is not touched (GC
! SET_SO2/KPP -> PSO4AQ). Cells done are flagged for wetscav, which then
! skips the liquid-cloud rainout of the three gases (already in CB).
!------------------------------------------------------------------------------
  SUBROUTINE MAM_CldChem_Uptake( vmr, vmrcw, cld, loffset, State_Grid )

    USE State_Grid_Mod,    ONLY : GrdState
    USE chem_mods,         ONLY : gas_pcnst
    USE modal_aero_data,   ONLY : ntot_amode, numptrcw_amode, modeptr_accum,  &
                                  lptr_nh4_cw_amode, lptr_no3_cw_amode,       &
                                  lptr_cl_cw_amode
    USE Mam_Gc_Access_Mod, ONLY : MAM_Get_CldGasFrac, MAM_Set_CldUptkDone

    REAL(r8),       INTENT(INOUT) :: vmr  (pcols,pver,gas_pcnst)
    REAL(r8),       INTENT(INOUT) :: vmrcw(pcols,pver,gas_pcnst)
    REAL(r8),       INTENT(IN)    :: cld  (pcols,pver)
    INTEGER,        INTENT(IN)    :: loffset
    TYPE(GrdState), INTENT(IN)    :: State_Grid

    REAL(r8), PARAMETER :: FC_MIN = 1.0e-4_r8   ! as SET_SO2
    INTEGER  :: I, J, L, n, m, s, lg, lc(ntot_amode)
    LOGICAL  :: ok
    REAL(fp) :: xg(3)
    REAL(r8) :: fc, g, c, dg, sumw, w(ntot_amode)

    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX
       n = J + (I-1)*State_Grid%NY
       CALL MAM_Get_CldGasFrac( I, J, L, ok, xg )
       fc = cld(n,L)
       ok = ok .AND. ( fc >= FC_MIN )
       CALL MAM_Set_CldUptkDone( I, J, L, ok )
       IF ( .NOT. ok ) CYCLE
       fc = MIN( fc, 1.0_r8 )

       ! gain weights = activated number per mode (accumulation forced > 0)
       DO m = 1, ntot_amode
          w(m) = 0.0_r8
          IF ( numptrcw_amode(m) > 0 )                                       &
             w(m) = MAX( 0.0_r8, vmrcw(n,L,numptrcw_amode(m)-loffset) )
       END DO
       w(modeptr_accum) = MAX( 1.0e-10_r8, w(modeptr_accum) )

       DO s = 1, 3
          SELECT CASE ( s )
          CASE ( 1 )
             lg = l_nh3g  ; lc = lptr_nh4_cw_amode(1:ntot_amode)
          CASE ( 2 )
             lg = l_hno3g ; lc = lptr_no3_cw_amode(1:ntot_amode)
          CASE ( 3 )
             lg = l_hclg  ; lc = lptr_cl_cw_amode (1:ntot_amode)
          END SELECT
          IF ( lg <= 0 ) CYCLE
          lg = lg - loffset

          g = MAX( 0.0_r8, vmr(n,L,lg) )
          c = 0.0_r8 ; sumw = 0.0_r8
          DO m = 1, ntot_amode
             IF ( lc(m) <= 0 ) CYCLE
             c    = c    + MAX( 0.0_r8, vmrcw(n,L,lc(m)-loffset) )
             sumw = sumw + w(m)
          END DO
          IF ( sumw <= 0.0_r8 ) CYCLE

          dg = fc * ( REAL( xg(s), r8 ) * ( g + c / fc ) - g )
          IF ( dg < 0.0_r8 ) THEN
             ! uptake: gas -> CB, by activated number
             DO m = 1, ntot_amode
                IF ( lc(m) <= 0 ) CYCLE
                vmrcw(n,L,lc(m)-loffset) = MAX( 0.0_r8,                      &
                     vmrcw(n,L,lc(m)-loffset) ) - dg * w(m) / sumw
             END DO
          ELSE IF ( dg > 0.0_r8 .AND. c > 0.0_r8 ) THEN
             ! release: CB -> gas, proportional to each mode's amount
             DO m = 1, ntot_amode
                IF ( lc(m) <= 0 ) CYCLE
                vmrcw(n,L,lc(m)-loffset) = MAX( 0.0_r8,                      &
                     vmrcw(n,L,lc(m)-loffset) ) * ( 1.0_r8 - dg / c )
             END DO
          ELSE
             CYCLE
          ENDIF
          vmr(n,L,lg) = g + dg
       END DO
    END DO
    END DO
    END DO

  END SUBROUTINE MAM_CldChem_Uptake

!------------------------------------------------------------------------------
! !IROUTINE: MAM_COLDSTART_FROM_GC
!
! !DESCRIPTION:
!  FAB (2026-09-18): cold start of the MAM interstitial
!  aerosol (physta%q) from the GEOS-Chem standard aerosol tracers of the
!  restart file, box by box. Called once, on the first MAM_DRIV call, when
!  mdo_coldstart = 1 (run namelist), after MAM_cold_start.
!
!  Replaces the former initialisation, where MAM_cold_start set every level
!  to the &chem_input surface composition (surface mass mixing ratio up to
!  the model top) and only accumulation-mode SO4/NO3/NH4 were overwritten
!  from SO4/NIT/NH4 -- at all levels, Junge layer and NAT included. That
!  put surface-like sea salt, dust and OA into the stratosphere, where MOSAIC
!  then released HCl (MAM/devnotes.md section 11.14.4).
!
!  Troposphere only: in stratospheric boxes (InStratMeso) all MAM aerosol
!  starts at zero, since stratospheric SO4/NIT belong to UCX (devnotes
!  section 11.14.5). Cloud-borne aerosol starts at zero (qqcw is zeroed at
!  allocation).
!
!  Mapping, GC tracer mass [kg] -> MAM species:
!    accumulation: SO4 + SS_SO4_MF*SALA -> so4 ; NIT -> no3 ; NH4 -> nh4
!                  SS_NA_MF*SALA -> nacl (Na+) ; SALACL -> cl
!                  DSTbin1-3 -> dust/ca/co3 ; BCPI -> bc
!                  OMOC_OPOA*OCPI -> pom ; SOAS -> soa
!    Aitken      : empty (spins up from nucleation and emissions)
!    coarse      : SO4s + SS_SO4_MF*SALC -> so4 ; NITs -> no3
!                  SS_NA_MF*SALC -> nacl ; SALCCL -> cl ; DSTbin4-7 -> dust/ca/co3
!    primary C   : BCPO -> bc ; OMOC_POA*OCPO -> pom
!    MOM         : none (no GC tracer in the restart)
!  DSTbin1-3 (r_eff <= 0.4 um) go to the accumulation mode, i.e. the same
!  0.5 um split as SALA/SALC. Dust composition OIM/Ca/CO3 = 0.95/0.02/0.03 in
!  both modes (HEMCO scale factors 5021-5029, normalised). OM/OC falls back
!  to 1.4 (POA) / 2.1 (OPOA) if State_Chm%OMOC_* is not set yet.
!  Number of each mode from its dry volume: N = sum(m/rho) * voltonumb_amode.
!------------------------------------------------------------------------------
  SUBROUTINE MAM_COLDSTART_FROM_GC( State_Chm, State_Grid, State_Met )

    USE Species_Mod,     ONLY : SpcConc
    USE State_Chm_Mod,   ONLY : ChmState, Ind_
    USE State_Grid_Mod,  ONLY : GrdState
    USE State_Met_Mod,   ONLY : MetState
    USE modal_aero_data, ONLY : ntot_amode, nspec_amode, lmassptr_amode,     &
                                lspectype_amode, specdens_amode,             &
                                numptr_amode, voltonumb_amode,               &
                                modeptr_accum, modeptr_coarse,               &
                                modeptr_pcarbon,                             &
                                lptr_so4_a_amode, lptr_no3_a_amode,          &
                                lptr_nh4_a_amode, lptr_nacl_a_amode,         &
                                lptr_cl_a_amode,  lptr_dust_a_amode,         &
                                lptr_ca_a_amode,  lptr_co3_a_amode,          &
                                lptr_bc_a_amode,  lptr_pom_a_amode,          &
                                lptr_soa_a_amode

    TYPE(ChmState), INTENT(IN) :: State_Chm
    TYPE(GrdState), INTENT(IN) :: State_Grid
    TYPE(MetState), INTENT(IN) :: State_Met

    ! Dust bins 1..NDST_ACC -> accumulation mode, the rest -> coarse mode
    INTEGER,  PARAMETER :: NDST = 7, NDST_ACC = 3
    ! Dust composition (other inorganic / Ca / CO3), HEMCO 5021-5029
    REAL(fp), PARAMETER :: DST_OIM_MF = 0.95_fp, DST_CA_MF = 0.02_fp,       &
                           DST_CO3_MF = 0.03_fp
    ! Fallback OM/OC ratios (GEOS-Chem defaults)
    REAL(fp), PARAMETER :: OMOC_POA_DEF = 1.4_fp, OMOC_OPOA_DEF = 2.1_fp

    TYPE(SpcConc), POINTER :: Spc(:)
    INTEGER  :: I, J, L, n, m, k, l1
    INTEGER  :: iSO4, iSO4s, iNIT, iNITs, iNH4, iSALA, iSALC, iSALACL
    INTEGER  :: iSALCCL, iBCPI, iBCPO, iOCPI, iOCPO, iSOAS, iDST(NDST)
    REAL(fp) :: rAD, dstAcc, dstCor, omocPOA, omocOPOA, drv
    CHARACTER(LEN=7) :: dstName

    Spc => State_Chm%Species

    iSO4    = Ind_('SO4'   );  iSO4s   = Ind_('SO4s'  )
    iNIT    = Ind_('NIT'   );  iNITs   = Ind_('NITs'  )
    iNH4    = Ind_('NH4'   )
    iSALA   = Ind_('SALA'  );  iSALC   = Ind_('SALC'  )
    iSALACL = Ind_('SALACL');  iSALCCL = Ind_('SALCCL')
    iBCPI   = Ind_('BCPI'  );  iBCPO   = Ind_('BCPO'  )
    iOCPI   = Ind_('OCPI'  );  iOCPO   = Ind_('OCPO'  )
    iSOAS   = Ind_('SOAS'  )
    DO k = 1, NDST
       WRITE( dstName, '(a6,i1)' ) 'DSTbin', k
       iDST(k) = Ind_( dstName )
    END DO

    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX
       n = J + (I-1)*State_Grid%NY

       ! Discard the MAM_cold_start (namelist) composition in every box
       DO m = 1, ntot_amode
          DO l1 = 1, nspec_amode(m)
             physta%q(n,L,lmassptr_amode(l1,m)) = 0.0_r8
          END DO
          physta%q(n,L,numptr_amode(m)) = 0.0_r8
       END DO

       ! Stratosphere: empty when MAM_STRAT_GATE is set (module header).
       ! .TRUE. on this branch -- UCX owns stratospheric SO4/NIT and the
       ! gates (#18-#21) keep MAM invisible there, so it starts with nothing.
       IF ( MAM_STRAT_GATE .AND. State_Met%InStratMeso(I,J,L) ) CYCLE

       rAD = 1.0_fp / State_Met%AD(I,J,L)

       omocPOA  = OMOC_POA_DEF
       omocOPOA = OMOC_OPOA_DEF
       IF ( ASSOCIATED( State_Chm%OMOC_POA ) ) THEN
          IF ( State_Chm%OMOC_POA(I,J)  > 0.0_fp ) omocPOA  = State_Chm%OMOC_POA(I,J)
       ENDIF
       IF ( ASSOCIATED( State_Chm%OMOC_OPOA ) ) THEN
          IF ( State_Chm%OMOC_OPOA(I,J) > 0.0_fp ) omocOPOA = State_Chm%OMOC_OPOA(I,J)
       ENDIF

       dstAcc = 0.0_fp
       dstCor = 0.0_fp
       DO k = 1, NDST
          IF ( k <= NDST_ACC ) THEN
             dstAcc = dstAcc + GCmass( iDST(k) )
          ELSE
             dstCor = dstCor + GCmass( iDST(k) )
          ENDIF
       END DO

       ! Accumulation mode
       m = modeptr_accum
       CALL Put( lptr_so4_a_amode(m),  GCmass(iSO4) + SS_SO4_MF * GCmass(iSALA) )
       CALL Put( lptr_no3_a_amode(m),  GCmass(iNIT)                             )
       CALL Put( lptr_nh4_a_amode(m),  GCmass(iNH4)                             )
       CALL Put( lptr_nacl_a_amode(m), SS_NA_MF * GCmass(iSALA)                 )
       CALL Put( lptr_cl_a_amode(m),   GCmass(iSALACL)                          )
       CALL Put( lptr_dust_a_amode(m), DST_OIM_MF * dstAcc                      )
       CALL Put( lptr_ca_a_amode(m),   DST_CA_MF  * dstAcc                      )
       CALL Put( lptr_co3_a_amode(m),  DST_CO3_MF * dstAcc                      )
       CALL Put( lptr_bc_a_amode(m),   GCmass(iBCPI)                            )
       CALL Put( lptr_pom_a_amode(m),  omocOPOA * GCmass(iOCPI)                 )
       CALL Put( lptr_soa_a_amode(m),  GCmass(iSOAS)                            )

       ! Coarse mode
       m = modeptr_coarse
       CALL Put( lptr_so4_a_amode(m),  GCmass(iSO4s) + SS_SO4_MF * GCmass(iSALC) )
       CALL Put( lptr_no3_a_amode(m),  GCmass(iNITs)                             )
       CALL Put( lptr_nacl_a_amode(m), SS_NA_MF * GCmass(iSALC)                  )
       CALL Put( lptr_cl_a_amode(m),   GCmass(iSALCCL)                           )
       CALL Put( lptr_dust_a_amode(m), DST_OIM_MF * dstCor                       )
       CALL Put( lptr_ca_a_amode(m),   DST_CA_MF  * dstCor                       )
       CALL Put( lptr_co3_a_amode(m),  DST_CO3_MF * dstCor                       )

       ! Primary carbon mode
       m = modeptr_pcarbon
       IF ( m > 0 ) THEN
          CALL Put( lptr_bc_a_amode(m),  GCmass(iBCPO)           )
          CALL Put( lptr_pom_a_amode(m), omocPOA * GCmass(iOCPO) )
       ENDIF

       ! Number from dry volume (as in MAM_cold_start)
       DO m = 1, ntot_amode
          drv = 0.0_fp
          DO l1 = 1, nspec_amode(m)
             drv = drv + MAX( 0.0_r8, physta%q(n,L,lmassptr_amode(l1,m)) )   &
                       / specdens_amode( lspectype_amode(l1,m) )
          END DO
          physta%q(n,L,numptr_amode(m)) = drv * voltonumb_amode(m)
       END DO

    END DO
    END DO
    END DO

    Spc => NULL()

    IF ( masterproc ) THEN
       IF ( MAM_STRAT_GATE ) THEN
          WRITE(*,*) 'MAM_COLDSTART_FROM_GC: MAM aerosol ' //               &
               'initialised from GC tracers (troposphere only)'
       ELSE
          WRITE(*,*) 'MAM_COLDSTART_FROM_GC: MAM aerosol ' //               &
               'initialised from GC tracers (all levels, MAM ungated aloft)'
       ENDIF
    ENDIF

  CONTAINS

    ! Mass [kg] of GC tracer id in box (I,J,L); 0 if the tracer is absent
    REAL(fp) FUNCTION GCmass( id )
      INTEGER, INTENT(IN) :: id
      GCmass = 0.0_fp
      IF ( id > 0 ) GCmass = MAX( Spc(id)%Conc(I,J,L), 0.0_fp )
    END FUNCTION GCmass

    ! Add mass [kg] to MAM species lptr as a mass mixing ratio [kg/kg]
    SUBROUTINE Put( lptr, mass )
      INTEGER,  INTENT(IN) :: lptr
      REAL(fp), INTENT(IN) :: mass
      IF ( lptr > 0 ) physta%q(n,L,lptr) = physta%q(n,L,lptr) + mass * rAD
    END SUBROUTINE Put

  END SUBROUTINE MAM_COLDSTART_FROM_GC

!------------------------------------------------------------------------------
! !IROUTINE: MAM_ACTIVATE_EVAP
!
! !DESCRIPTION:
!  Transfer mass between interstitial (q) and cloud-borne (qqcw / MAMCB*) MAM
!  tracers based on the cloud-fraction tendency over one chemistry timestep.
!
!  ACTIVATION  (dCLDF > 0):  the newly clouded volume fraction dCLDF of the
!    grid cell is assumed to contain interstitial aerosol at the grid-mean
!    concentration.  The fraction f_act activates into cloud droplets, where
!    f_act = MIN(1, κ · 27 · Dd³ · Ss² / (4·A³)) with Ss = 0.3 % (stratiform).
!    Both κ and Dd are mode- and grid-point-specific, updated by calcsize /
!    wateruptake earlier in the same MAM_DRIV call.
!
!  EVAPORATION (dCLDF < 0):  the fraction |dCLDF| / CLDF_prev of the cloud
!    volume evaporates, releasing that fraction of the CB mass back to the
!    interstitial pool.
!
!  CLOUD-FREE (CLDF < CF_clear):  all CB is released, whatever dCLDF.
!    Needed since CB is vertically diffused in vdiff_mod (FAB 2026-09-28).
!
!  CLOUD CYCLING (FAB devnotes 11.25.27, namelist mam_cb_cycle_tau, 2 h):
!    at any CLDF, a fraction r = 1 - exp(-dt/tau) of the cloud volume is
!    renewed each step: the cloud evaporates r x CLDF of its volume (CB
!    fraction r -> interstitial, same mode) and forms the same volume in
!    clear air (activation as above with dCLDF = r x CLDF), both from the
!    pre-cycling state. Net CLDF unchanged. Gives the cloud-borne pool the
!    return path to clear air that it lacks at constant cloud fraction.
!
!  On the first call (is_firstcall = .TRUE.) only the CLDF snapshot is stored;
!  no transfer is performed to avoid a cold-start spike.
!
!  PHASE (FAB 2026-10-16/26, hardwired 11.29): CLDF above is the liquid
!    activating fraction with the Henning cutoff (see Cf_Act), so CB follows
!    droplets only (E3SM); a glaciating cloud releases its CB (Bergeron).
!------------------------------------------------------------------------------
SUBROUTINE MAM_ACTIVATE_EVAP( State_Grid, State_Met, State_Chm, Spc, is_firstcall )

    USE State_Grid_Mod, ONLY : GrdState
    USE State_Met_Mod,  ONLY : MetState
    USE State_Chm_Mod,  ONLY : ChmState
    USE Species_Mod,    ONLY : SpcConc
    USE Mam_Gc_Access_Mod, ONLY : MAM_ActFrac      ! FAB 2026-11-02
    USE Mam_Gc_Access_Mod, ONLY : MAM_ActSs2CB, MAM_ActFiMax   ! FAB 11.29
    USE Mam_Gc_Access_Mod, ONLY : MAM_CBCycleTau   ! FAB 11.25.27

    TYPE(GrdState), INTENT(IN)    :: State_Grid
    TYPE(MetState), INTENT(IN)    :: State_Met
    TYPE(ChmState), INTENT(IN)    :: State_Chm
    TYPE(SpcConc),  INTENT(INOUT) :: Spc(:)
    LOGICAL,        INTENT(IN)    :: is_firstcall

    ! Köhler constant: A = 2.1e-9 m → 4·A³ = 3.7044e-26 m³. Supersaturation
    ! S^2 (namelist mam_act_ss_cb, 0.3 %) and Henning cutoff (mam_act_fimax)
    ! are set below from &mamdep_input (devnotes 11.29).
    REAL(fp), PARAMETER :: A3_x4 = 3.7044e-26_fp   ! 4·(2.1e-9)³  [m³]
    ! Below this cloud fraction a box is cloud-free: all CB is released
    REAL(fp), PARAMETER :: CF_clear = 1.0e-3_fp

    INTEGER  :: I, J, L, s, s_cb, m
    REAL(fp) :: CF, CF_prev, dCF, f_act, delta
    REAL(fp) :: tau, rcyc, d_ev, d_ac
    REAL(fp) :: Ss2_s, fi_max

    Ss2_s  = MAM_ActSs2CB()
    fi_max = MAM_ActFiMax()

    ! On first call: snapshot the activating cloud fraction and return
    ! without any transfer.
    IF (is_firstcall) THEN
      DO L = 1, State_Grid%NZ
      DO J = 1, State_Grid%NY
      DO I = 1, State_Grid%NX
        CLDF_prev(I,J,L) = Cf_Act( I, J, L )
      END DO
      END DO
      END DO
      RETURN
    END IF

    ! FAB (11.25.27): renewed cloud-volume fraction per step
    ! (namelist mam_cb_cycle_tau [h], default 2, <= 0 = off)
    tau  = MAM_CBCycleTau()
    rcyc = 0.0_fp
    IF ( tau > 0.0_fp ) rcyc = 1.0_fp - EXP( -deltat / ( tau * 3600.0_fp ) )

    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX

      CF      = Cf_Act( I, J, L )
      CF_prev = CLDF_prev(I,J,L)
      dCF     = CF - CF_prev

      ! FAB: cloud-free box -> release all CB to interstitial. CB is now
      ! vertically diffused (vdiff_mod), which carries it into boxes with
      ! no cloud; with CF staying ~0 the dCF<0 rule below never fires
      ! there. Mixing droplets into clear air = evaporation.
      IF ( CF < CF_clear ) THEN
        DO s = 1, nmamgc
          IF (mamgc(s)%iscb) CYCLE
          s_cb = cb_partner(s)
          IF (s_cb < 0) CYCLE
          delta = MAX(Spc(mamgc(s_cb)%gcind)%Conc(I,J,L), 0.0_fp)
          Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) = Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) - delta
          Spc(mamgc(s)%gcind)%Conc(I,J,L)    = Spc(mamgc(s)%gcind)%Conc(I,J,L)    + delta
        END DO
        CLDF_prev(I,J,L) = CF
        CYCLE
      END IF

      ! FAB (11.25.27): cloud cycling at constant CLDF (evaporate r x CF of
      ! the cloud volume, form the same volume in clear air)
      IF ( rcyc > 0.0_fp ) THEN
        DO s = 1, nmamgc
          IF (mamgc(s)%iscb) CYCLE
          s_cb = cb_partner(s)
          IF (s_cb < 0) CYCLE
          m = mamgc(s)%modId
          f_act = MAM_ActFrac( m, State_Chm%GCMAM(m)%hygro(I,J,L),           &
                             State_Chm%GCMAM(m)%nudryrad(I,J,L),        &
                             Ss2_s, A3_x4, mamgc(s)%isnum )
          d_ev = rcyc * MAX(Spc(mamgc(s_cb)%gcind)%Conc(I,J,L), 0.0_fp)
          d_ac = f_act * MAX(Spc(mamgc(s)%gcind)%Conc(I,J,L), 0.0_fp) * rcyc * CF
          Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) = Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) - d_ev + d_ac
          Spc(mamgc(s)%gcind)%Conc(I,J,L)    = Spc(mamgc(s)%gcind)%Conc(I,J,L)    + d_ev - d_ac
        END DO
      END IF

      IF (ABS(dCF) < 1.0e-10_fp) CYCLE

      DO s = 1, nmamgc
        IF (mamgc(s)%iscb) CYCLE
        s_cb = cb_partner(s)
        IF (s_cb < 0) CYCLE

        m = mamgc(s)%modId

        IF (dCF > 0.0_fp) THEN
          ! Activation: f_act fraction of interstitial in the newly clouded
          ! volume dCF transfers to CB.
          f_act = MAM_ActFrac( m, State_Chm%GCMAM(m)%hygro(I,J,L),           &
                             State_Chm%GCMAM(m)%nudryrad(I,J,L),        &
                             Ss2_s, A3_x4, mamgc(s)%isnum )
          delta = f_act * MAX(Spc(mamgc(s)%gcind)%Conc(I,J,L), 0.0_fp) * dCF
          Spc(mamgc(s)%gcind)%Conc(I,J,L)    = Spc(mamgc(s)%gcind)%Conc(I,J,L)    - delta
          Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) = Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) + delta

        ELSE
          ! Evaporation: fraction |dCF|/CF_prev of CB releases back to interstitial.
          delta = MAX(Spc(mamgc(s_cb)%gcind)%Conc(I,J,L), 0.0_fp)        &
                  * ABS(dCF) / MAX(CF_prev, 1.0e-6_fp)
          Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) = Spc(mamgc(s_cb)%gcind)%Conc(I,J,L) - delta
          Spc(mamgc(s)%gcind)%Conc(I,J,L)    = Spc(mamgc(s)%gcind)%Conc(I,J,L)    + delta
        END IF

      END DO

      CLDF_prev(I,J,L) = CF

    END DO
    END DO
    END DO

CONTAINS

    ! FAB (2026-10-16/26; hardwired 11.29): activating cloud fraction =
    ! liquid part of CLDF with the Henning et al. (2004) mixed-phase cutoff,
    ! CLDF x max(0, 1 - fi/fi_max), ice mass fraction fi = QI/(QL+QI) (T ramp
    ! 237-258 K where no condensate). CB = aerosol in droplets; in glaciating
    ! or ice cloud it is released (Bergeron). Removed options: whole CLDF,
    ! liquid fraction without the cutoff (tag rc3-2026-11).
    FUNCTION Cf_Act( II, JJ, LL ) RESULT( cfl )
      INTEGER, INTENT(IN) :: II, JJ, LL
      REAL(fp)            :: cfl, ql, qi, fl
      ql = MAX( State_Met%QL(II,JJ,LL), 0.0_fp )
      qi = MAX( State_Met%QI(II,JJ,LL), 0.0_fp )
      IF ( ql + qi > 1.0e-12_fp ) THEN
        fl = ql / ( ql + qi )
      ELSE
        fl = MIN( 1.0_fp, MAX( 0.0_fp,                                      &
                  ( State_Met%T(II,JJ,LL) - 237.0_fp ) / 21.0_fp ) )
      END IF
      fl = MAX( 0.0_fp, 1.0_fp - ( 1.0_fp - fl ) / fi_max )
      cfl = State_Met%CLDF(II,JJ,LL) * fl
    END FUNCTION Cf_Act

END SUBROUTINE MAM_ACTIVATE_EVAP

!-----------------------------------------------------------------

SUBROUTINE MAM_INIT( Input_Opt, State_Chm,  State_Diag, State_Grid, RC )

    USE Input_Opt_Mod,  ONLY : OptInput
    USE Species_Mod,    ONLY : SpcConc
    USE State_Chm_Mod,  ONLY : ChmState
    USE State_Chm_Mod,  ONLY : Ind_
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Diag_Mod, ONLY : DgnState

    USE TIME_MOD,     ONLY : GET_TS_CHEM

    USE mam_utils, ONLY :endrun, plev, ncol_for_outfld  
    USE physics_buffer, only: physics_buffer_desc 
    USE physics_types, only : physics_state
    USE modal_aero_data, only: numptr_amode, lptr_so4_a_amode, &
                               lptr_bc_a_amode, lptr_nacl_a_amode,&
                               lptr_pom_a_amode, lptr_soa_a_amode,&
                               lptr_dust_a_amode, lptr_nh4_a_amode,&
                               lptr_no3_a_amode,lptr_ca_a_amode,&
                               lptr_cl_a_amode,lptr_co3_a_amode,&
                               lptr_mom_a_amode, ntot_amode,       &
                               modeptr_accum, modeptr_aitken, modeptr_coarse   !FAB Step 3

    USE modal_aero_initialize_data, only: MAM_init_basics, MAM_ALLOCATE
    USE mam_opt, only: mam_init_opt
    USE Mam_Gc_Access_Mod, ONLY : MAM_Init_Access,                             & ! FAB Step 5
                                  MAM_Access_Check,                            & ! FAB 11.29
                                  MAM_Init_CldUptake,                          & ! FAB 11.25.25
                                  MAM_CBCycleTau, MAM_CldHalCB,                & ! FAB 11.25.27/31
                                  MAM_ActSs2Conv, MAM_ActSs2CB,                & ! FAB 11.29
                                  MAM_ActFiMax, MAM_CBVdFog,                   & ! FAB 11.29
                                  MAM_Set_ActLnSg                                ! FAB 2026-11-02
    USE modal_aero_data, only: alnsg_amode   ! FAB 2026-11-02
    USE Mam_Gc_Access_Mod, ONLY : MAM_SSGateCont   ! FAB TEST 2026-11-23
    USE Mam_Gc_Access_Mod, ONLY : MAM_SSCpHMosaic  ! FAB TEST 2026-12-01
    ! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt   ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid  ! Grid State object

!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag  ! Diagnostics State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC          ! Success or failure?
!!

    INTEGER :: species_class(pcnst) = -1
    INTEGER  :: m , i ,j, s 
    CHARACTER * 12 :: tmp

    
    
!-------initialise namelist parameters

!   mdo_gaschem=1
!   mdo_cloudchem =1

!   mdo_gasaerexch=1
!   mdo_rename=1
!   mdo_newnuc=1
!   mdo_coag=1

   is_cbsim = .true.


   masterproc = Input_Opt%amIRoot

!FAB test restart functionning      
   lfirstcall = .true.

! Chemistry timestep [s]
   deltat  = GET_TS_CHEM()


pcols = State_Grid%NX *  State_Grid%Ny
pver  = State_Grid%NZ
plev = pver

!this control diag file printing in mam ...
!set to 1 for limiting printing
!anyway you should revisit these printing in GC context.
ncol_for_outfld = 1

CALL MAM_init_basics(pbuf)

!allocate MAM state object
CALL MAM_ALLOCATE (physta,ptend )

! allocate and init OPTICS

CALL MAM_INIT_OPT()


!allocate specific GC diqg usefull for mam  
ALLOCATE( PSO4AQ_RATE(State_Grid%NX,State_Grid%NY,State_Grid%NZ) )
ALLOCATE( H2SO4_RATE(State_Grid%NX,State_Grid%NY,State_Grid%NZ) )
!FAB Step 2b: sea-salt aqueous SO4 production (1 = fine, 2 = coarse)
ALLOCATE( PSO4SS_RATE(State_Grid%NX,State_Grid%NY,State_Grid%NZ,2) )
PSO4SS_RATE = 0.0_fp



!Initialize MAM4/GC transported tracer info  

nmamgc = State_Chm%nMam
allocate(mamgc(State_Chm%nMam)) 

DO i = 1, State_Chm%nMam
 m = State_Chm%map_Mam(i) 
 mamgc(i)%name = State_Chm%SpcData(m )%Info%name 
 mamgc(i)%gcind = m 
 mamgc(i)%modId =State_Chm%SpcData(m )%Info%MamModId
 mamgc(i)%isnum = State_Chm%SpcData(m )%Info%MP_SizeResNum
 mamgc(i)%iscb = State_Chm%SpcData(m )%Info%Is_CloudBorne
! add maping info for mam q and qqcw states 
! test name and  for cloud borne simulation - important species in q and qqcw have the same indexing
 s=4 ! work only for MAMXXX naming convention
 IF (is_cbsim .and. mamgc(i)%iscb) s=6
 mamgc(i)%mamind =-1
 !mam modal indices should match existing species and be > 0 
 !should also be consistent with the allocation state of 
 !the chem state%GCMAM(mode)%XXX(:,:,:) in /headers
 !t.b.d make a security test with explicit error message
 IF (mamgc(i)%name(s:s+1) == 'Nu') mamgc(i)%mamind = numptr_amode(mamgc(i)%modId)
 IF (mamgc(i)%name(s:s+2) == 'SO4') mamgc(i)%mamind = lptr_so4_a_amode(mamgc(i)%modId)
 IF (mamgc(i)%name(s:s+1) == 'BC') mamgc(i)%mamind =  lptr_bc_a_amode(mamgc(i)%modId)
 IF (mamgc(i)%name(s:s+2) == 'POM') mamgc(i)%mamind = lptr_pom_a_amode(mamgc(i)%modId)
 IF (mamgc(i)%name(s:s+2) == 'SOA') mamgc(i)%mamind = lptr_soa_a_amode(mamgc(i)%modId)
 IF (mamgc(i)%name(s:s+3) == 'SSLT') mamgc(i)%mamind = lptr_nacl_a_amode(mamgc(i)%modId)
 IF (mamgc(i)%name(s:s+3) == 'DUST') mamgc(i)%mamind = lptr_dust_a_amode(mamgc(i)%modId)
! MOSAIC species / consider NH4 for default 
#if ( ( defined MODAL_AERO_4MODE_MOM ) && ( defined MOSAIC_SPECIES ) )
IF (mamgc(i)%name(s:s+2) == 'NH4') mamgc(i)%mamind = lptr_nh4_a_amode(mamgc(i)%modId)
IF (mamgc(i)%name(s:s+2) == 'NO3') mamgc(i)%mamind = lptr_no3_a_amode(mamgc(i)%modId)
IF (mamgc(i)%name(s:s+2) == 'MOM') mamgc(i)%mamind = lptr_mom_a_amode(mamgc(i)%modId)
IF (mamgc(i)%name(s:s+1) == 'CA') mamgc(i)%mamind = lptr_ca_a_amode(mamgc(i)%modId)
IF (mamgc(i)%name(s:s+1) == 'CL') mamgc(i)%mamind = lptr_cl_a_amode(mamgc(i)%modId)
IF (mamgc(i)%name(s:s+2) == 'CO3') mamgc(i)%mamind = lptr_co3_a_amode(mamgc(i)%modId)
! FAB (devnotes 11.27): halide passengers have no lptr_* pointer in MAMLIB;
! found by species type. MAMBR<m>/MAMCBBR<m> and MAMI<m>/MAMCBI<m> (I + digit).
IF (mamgc(i)%name(s:s+1) == 'BR') mamgc(i)%mamind = Passenger_Ptr( mamgc(i)%modId, 'bromide' )
IF (mamgc(i)%name(s:s) == 'I' .AND. VERIFY( mamgc(i)%name(s+1:s+1), '123456789' ) == 0 ) &
   mamgc(i)%mamind = Passenger_Ptr( mamgc(i)%modId, 'iodide' )
#endif
 
IF  (masterproc .and. mamgc(i)%mamind < 0.0e+0_f8 ) then 
        CALL endrun('Stoping in MAM_INIT, GC species not consistent with MAM species, check species_database.yml') 
END IF          
! to be updated when adding species to MAM
END DO

 IF (is_cbsim .and. .not.any(mamgc(:)%iscb)) then
     stop
 END IF

! FAB (devnotes 11.25.40.6, 11.29): species-database keys of the MAM species
 CALL Check_MAM_SpcDB( State_Chm )

! Build interstitial → CB partner mapping (matched by mamind + modId).
 ALLOCATE(cb_partner(nmamgc))
 cb_partner = -1
 IF (is_cbsim) THEN
   DO i = 1, nmamgc
     IF (mamgc(i)%iscb) CYCLE
     DO j = 1, nmamgc
       IF (mamgc(j)%iscb .and. &
           mamgc(j)%mamind == mamgc(i)%mamind .and. &
           mamgc(j)%modId  == mamgc(i)%modId ) THEN
         cb_partner(i) = j
         EXIT
       END IF
     END DO
   END DO
 END IF

! Allocate cloud-fraction history for activation/evaporation tendency.
 ALLOCATE(CLDF_prev(State_Grid%NX, State_Grid%NY, State_Grid%NZ))
 CLDF_prev = 0.0_fp

! FAB (MAM-decouple-std, Steps 3/3b): interstitial Cl-/NO3- tracers for the
! KPP SALACL/SALCCL and NIT/NITs shadowing (MAM_KPP_Shadow_In/Out). The
! suffix is the MAM mode number (MamModId); check the MAM4 ordering.
 IF ( modeptr_accum /= 1 .OR. modeptr_aitken /= 2 .OR. modeptr_coarse /= 3 ) &
   CALL endrun('MAM_INIT: shadowing assumes MAM4 modes 1/2/3 = accum/aitken/coarse')
 id_MAMCL1  = Ind_('MAMCL1' ) ; id_MAMCL2  = Ind_('MAMCL2' ) ; id_MAMCL3  = Ind_('MAMCL3' )
 id_MAMNO31 = Ind_('MAMNO31') ; id_MAMNO32 = Ind_('MAMNO32') ; id_MAMNO33 = Ind_('MAMNO33')
 lshadow_cl  = ( id_MAMCL1  > 0 .AND. id_MAMCL3  > 0 )
 lshadow_no3 = ( id_MAMNO31 > 0 .AND. id_MAMNO33 > 0 )
 id_NIT_s    = Ind_('NIT'   ) ; id_NITs_s   = Ind_('NITs'  )
 id_SALACL_s = Ind_('SALACL') ; id_SALCCL_s = Ind_('SALCCL')
 id_SO4s_s   = Ind_('SO4s'  )
 id_MAMCBCL1 = Ind_('MAMCBCL1') ; id_MAMCBCL2 = Ind_('MAMCBCL2') ; id_MAMCBCL3 = Ind_('MAMCBCL3')
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: KPP SALACL/SALCCL shadowed from MAM Cl- (trop only) : ', lshadow_cl
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: KPP NIT/NITs shadowed from MAM NO3- (trop only) : ', lshadow_no3
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: continuous sea-salt halogen gate (TEST): ', MAM_SSGateCont()
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: KPP coarse sea-salt H+ from MOSAIC mode 3 (TEST): ', MAM_SSCpHMosaic()
 ! FAB (devnotes 11.27): halide passengers
 id_MAMBR1   = Ind_('MAMBR1'  ) ; id_MAMBR3   = Ind_('MAMBR3'  )
 id_MAMI1    = Ind_('MAMI1'   ) ; id_MAMI3    = Ind_('MAMI3'   )
 id_MAMCBBR1 = Ind_('MAMCBBR1') ; id_MAMCBBR3 = Ind_('MAMCBBR3')
 id_MAMCBI1  = Ind_('MAMCBI1' ) ; id_MAMCBI3  = Ind_('MAMCBI3' )
 id_BrSALA_s = Ind_('BrSALA'  ) ; id_BrSALC_s = Ind_('BrSALC'  )
 id_ISALA_s  = Ind_('ISALA'   ) ; id_ISALC_s  = Ind_('ISALC'   )
 DO m = 1, MIN( ntot_amode, 4 )
    lptr_br_gc(m) = Passenger_Ptr( m, 'bromide' ) ; lptr_i_gc(m) = Passenger_Ptr( m, 'iodide' )
 END DO
 ! FAB (hardwired devnotes 11.31, former switch mam_halide_passenger): the
 ! passengers are always on; MAMLIB carries br/i in modes 1/3 (pcnst 58).
 IF ( id_MAMBR1 <= 0 .OR. id_MAMBR3 <= 0 .OR. id_MAMI1 <= 0 .OR. id_MAMI3 <= 0 .OR.   &
      id_MAMCBBR1 <= 0 .OR. id_MAMCBBR3 <= 0 .OR. id_MAMCBI1 <= 0 .OR. id_MAMCBI3 <= 0 ) &
   CALL endrun('MAM_INIT: halide passengers MAMBR1/3, MAMI1/3, MAMCBBR1/3, MAMCBI1/3 missing in the species database (devnotes 11.31)')
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: KPP BrSALx/ISALx shadowed from MAM Br-/I- passengers (trop only, hardwired 11.31)'

! FAB (MAM-decouple-std, Step 5): cache the MAM species indices used by code
! outside the KPP integrator (mam_gc_access_mod). The accessors also self-
! initialise on first use, so this is only to keep the cost out of the run loop.
 CALL MAM_Init_Access()
 ! FAB (devnotes 11.29): physics formerly behind namelist switches is
 ! hardwired; stop if a species it needs is missing or the namelist asks for
 ! a removed option.
 IF ( LEN_TRIM( MAM_Access_Check() ) > 0 )                                     &
   CALL endrun( 'MAM_INIT: ' // TRIM( MAM_Access_Check() ) )
 ! Cloud chemistry hardwired: cloud pH from CB ions/FC, cloud-water NH3/HNO3/
 ! HCl uptake into CB, aqueous SO4 split by CB number. Still in &cldchem_input:
 ! mam_cb_cycle_tau (default 2 h) and mam_cldchem_halide_cb (default 0).
 CALL MAM_Init_CldUptake( State_Grid%NX, State_Grid%NY, State_Grid%NZ )
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: CB cloud-cycling time scale [h] (mam_cb_cycle_tau, <=0 off) : ', MAM_CBCycleTau()
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: KPP in-cloud Cl- from cloud-borne Cl- (mam_cldchem_halide_cb, trop only) : ', MAM_CldHalCB()
 ! Sea-salt alkalinity hardwired (former &ssalk_input mam_ssalk_shadow):
 ! KPP SALAAL/SALCAL + halogen acidity gate from MOSAIC CaCO3, troposphere.
 ! Wet removal and activation hardwired (former &mamdep_input switches, see
 ! mam_gc_access_mod): in-cloud-only CB rainout + interstitial ice-cloud
 ! rainout, STD coarse washout + snow washout, Henning activation cloud
 ! fraction, lognormal fm/fn. Parameters still in &mamdep_input:
 CALL MAM_Set_ActLnSg( REAL( alnsg_amode(1:ntot_amode), fp ) )
 IF ( masterproc ) WRITE(*,'(a,2f7.3,a,f6.3,a,f7.4)') ' MAM_INIT: activation S [%] conv/CB (mam_act_ss_conv/cb):', &
                              100.0_fp*SQRT( MAM_ActSs2Conv() ), 100.0_fp*SQRT( MAM_ActSs2CB() ),             &
                              '  Henning fi_max (mam_act_fimax):', MAM_ActFiMax(),                          &
                              '  CB fog vd [m/s] (mam_cb_vdfog):', MAM_CBVdFog()
 IF ( masterproc ) WRITE(*,*) 'MAM_INIT: lognormal activation, ln(sg) ', REAL( alnsg_amode(1:ntot_amode), fp )

END SUBROUTINE MAM_INIT

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.40.6, 11.29): check the species-database keys of the MAM
! species (MamModId > 0) against what the MAM code reads (see the header of
! run/shared/species_database_mam.yml). Stops on a missing or invalid needed
! key; warns (root, once per key) on keys that are set but ignored, so that
! run directories with the pre-11.29 rc3 block keep running.
!------------------------------------------------------------------------------
SUBROUTINE Check_MAM_SpcDB( State_Chm )

    USE Precision_Mod,  ONLY : MISSING
    USE State_Chm_Mod,  ONLY : ChmState
    USE Species_Mod,    ONLY : Species
    USE mam_utils,      ONLY : endrun

    TYPE(ChmState), INTENT(IN) :: State_Chm

    TYPE(Species), POINTER :: S
    INTEGER                :: N
    INTEGER                :: nAerScav, nCoarse, nKcCB, nRo23
    CHARACTER(LEN=255)     :: msg

#ifdef LUO_WETDEP
    CALL endrun( 'MAM_INIT: LUO_WETDEP is not supported with MAM (devnotes 11.29)' )
#endif
    nAerScav = 0 ; nCoarse = 0 ; nKcCB = 0 ; nRo23 = 0
    DO N = 1, State_Chm%nSpecies
       S => State_Chm%SpcData(N)%Info
       IF ( S%MamModId <= 0 ) CYCLE
       msg = ''
       IF ( S%MamModId > 4 )                                   msg = 'MamModId not in 1-4'
       IF ( S%MP_SizeResAer .EQV. S%MP_SizeResNum )            msg = 'needs one of MP_SizeResAer / MP_SizeResNum'
       IF ( S%WD_Is_DSTbin )                                   msg = 'WD_Is_DSTbin must be false'
       IF ( S%Is_CloudBorne ) THEN
          IF ( ANY( S%WD_RainoutEff < 0.0_fp ) )               msg = 'needs WD_RainoutEff(1:3) >= 0'
          IF ( ANY( S%WD_KcScaleFac /= MISSING ) ) nKcCB = nKcCB + 1
       ELSE
          IF ( ANY( S%WD_KcScaleFac < 0.0_fp ) )               msg = 'needs WD_KcScaleFac(1:3) >= 0'
          IF ( S%WD_RainoutEff(1) < 0.0_fp )                   msg = 'needs WD_RainoutEff(1) >= 0'
          IF ( S%Is_DryDep .AND. .NOT. S%DD_DustDryDep )       msg = 'needs DD_DustDryDep: true'
          IF ( ANY( S%WD_RainoutEff(2:3) /= MISSING ) ) nRo23 = nRo23 + 1
       ENDIF
       IF ( S%WD_AerScavEff /= MISSING ) nAerScav = nAerScav + 1
       IF ( S%WD_CoarseAer )              nCoarse  = nCoarse  + 1
       IF ( LEN_TRIM( msg ) > 0 )                                             &
          CALL endrun( 'MAM_INIT: species_database.yml, ' // TRIM( S%Name ) // ': ' // TRIM( msg ) )
    ENDDO
    S => NULL()
    IF ( masterproc .AND. nAerScav + nCoarse + nKcCB + nRo23 > 0 ) WRITE(*,'(a,4i4,a)')                 &
       ' MAM_INIT: species_database.yml keys IGNORED for MAM (WD_AerScavEff, WD_CoarseAer, KcScale on CB, '// &
       'RainoutEff(2:3) on interstitial):', nAerScav, nCoarse, nKcCB, nRo23,                                 &
       ' species; see run/shared/species_database_mam.yml'

END SUBROUTINE Check_MAM_SpcDB

!------------------------------------------------------------------------------
! !IROUTINE: MAM_KPP_Shadow_In
!
! !DESCRIPTION: FAB (MAM-decouple-std, Step 3). Called per grid box in
!  fullchem_mod.F90 right after the KPP C vector is filled from
!  State_Chm%Species (all species in molec/cm3 at that point).
!
!  KPP keeps SALACL/SALCCL as reactants of the sea-salt halogen reactions
!  (N2O5, ClNO3, ClNO2, HOCl, HOBr, OH, IONO, IONO2, HOI + Cl-;
!  fullchem.eqn:1702-1768) and uses them for the Cl- molarity in
!  Get_Halide_SsaConc. MAM (MOSAIC) is the prognostic owner of aerosol Cl-,
!  so the KPP values are overwritten ("shadowed") with MAM interstitial Cl-:
!     C(SALACL) = sum over accumulation + Aitken modes of MAM Cl-
!     C(SALCCL) = MAM Cl- of the coarse mode
!  Cloud-borne Cl- is excluded (aerosol-water chemistry; cloud water is
!  handled separately, Step 4). MAM Cl tracers have MW 35.45 like SALACL,
!  so molecule numbers are copied directly.
!
!  FAB (MAM-decouple-std, Step 3b). Same treatment for the KPP fine/coarse
!  nitrate NIT/NITs, which are produced by NO3 hydrolysis on sea salt
!  (fullchem.eqn:1697-1698), consumed by particulate nitrate photolysis
!  (PHOTOL 130-133) and read by the N2O5 uptake rate law -- all processes that
!  belong to the MAM/MOSAIC nitrate, not to a separate STD pool.
!  **Tropospheric boxes only**: in the stratosphere STD NIT is the UCX NAT
!  (PSC) nitrate reservoir (ucx_mod.F90:1126-1152) and the PSC flag
!  natSurface = pscBox .and. C(NIT) > 0 (fullchem_HetStateFuncs.F90:239);
!  overwriting it with MAM nitrate would break PSC chemistry.  MAM NO3
!  tracers have MW 62 like NIT, so molecule numbers are copied directly.
!------------------------------------------------------------------------------
SUBROUTINE MAM_KPP_Shadow_In( I, J, L, State_Chm, State_Met )

    USE gckpp_Global,     ONLY : C, MW
    USE gckpp_Parameters, ONLY : ind_SALACL, ind_SALCCL
    USE gckpp_Parameters, ONLY : ind_NIT,    ind_NITs
    USE gckpp_Parameters, ONLY : ind_SALAAL, ind_SALCAL
    USE gckpp_Parameters, ONLY : ind_HNO3                     ! FAB 11.25.30
    USE gckpp_Parameters, ONLY : ind_BrSALA, ind_BrSALC, ind_ISALA, ind_ISALC   ! FAB 11.27
    USE State_Chm_Mod,    ONLY : ChmState
    USE State_Met_Mod,    ONLY : MetState
    USE Mam_Gc_Access_Mod, ONLY : MAM_SSAlk   ! FAB 11.25.28

    INTEGER,        INTENT(IN)    :: I, J, L
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! FAB 11.27: INOUT for the passenger first-step init
    TYPE(MetState), INTENT(IN) :: State_Met

    REAL(fp) :: alk, falk

    ! FAB (MAM-decouple-std, strat gate): chloride also troposphere only, same
    ! boxes as the MOSAIC gate in MAM_DRIV (InStratMeso = .not. InTroposphere,
    ! calc_met_mod.F90). Above the tropopause MAM is chemically inert and KPP
    ! keeps its own (STD) SALACL/SALCCL. Same gate as MAM_KPP_Shadow_Out.
    IF ( lshadow_cl .AND. State_Met%InTroposphere(I,J,L) ) THEN
       C(ind_SALACL) = REAL( Pos( id_MAMCL1 ) + Pos( id_MAMCL2 ), kind=KIND(C) )
       C(ind_SALCCL) = REAL( Pos( id_MAMCL3 ),                    kind=KIND(C) )
    ENDIF

    ! Step 3b: nitrate, troposphere only (same gate as MAM_KPP_Shadow_Out)
    IF ( lshadow_no3 .AND. State_Met%InTroposphere(I,J,L) ) THEN
       ! FAB (devnotes 11.25.30, register #22/#37): the STD NIT/NITs left in a
       ! tropospheric box are zeroed after every chemistry step (Shadow_Out),
       ! and no STD NIT/NITs is emitted under MAM, so whatever is found here
       ! came from the stratosphere (UCX NAT advected down, or the box was
       ! stratospheric last step). Give that nitrogen to HNO3 before the
       ! shadow overwrites it (was a one-way N sink). Skipped at the first
       ! step: restart NIT/NITs are STD values already put into MAM by the
       ! cold start.
       IF ( shadowStarted ) THEN
          C(ind_HNO3) = C(ind_HNO3) + REAL( Pos( id_NIT_s ) + Pos( id_NITs_s ), &
                                            kind=KIND(C) )
       ENDIF
       C(ind_NIT)  = REAL( Pos( id_MAMNO31 ) + Pos( id_MAMNO32 ), kind=KIND(C) )
       C(ind_NITs) = REAL( Pos( id_MAMNO33 ),                     kind=KIND(C) )
    ENDIF

    ! FAB (devnotes 11.27): sea-salt halides from the MAM passengers, troposphere
    ! only (same gate as Cl-). KPP fine BrSALA/ISALA <-> mode 1, coarse
    ! BrSALC/ISALC <-> mode 3, interstitial (as SALACL; cloud-borne Br-/I- share
    ! the change in Shadow_Out when mam_cldchem_halide_cb is on). First
    ! chemistry step: where MAM holds no Br-/I- yet (cold start, or restart from
    ! a run without passengers), initialise the passengers from the STD tracers.
    ! Afterwards any STD BrSALx/ISALx found in the troposphere is discarded (the
    ! STD tracers are zeroed after KPP; sea-salt Br- is emitted into MAMBR1/3).
    IF ( State_Met%InTroposphere(I,J,L) ) THEN   ! passengers hardwired 11.31
       IF ( .NOT. shadowStarted ) THEN
          CALL Init_From_STD( id_MAMBR1, id_MAMCBBR1, id_BrSALA_s )
          CALL Init_From_STD( id_MAMBR3, id_MAMCBBR3, id_BrSALC_s )
          CALL Init_From_STD( id_MAMI1,  id_MAMCBI1,  id_ISALA_s  )
          CALL Init_From_STD( id_MAMI3,  id_MAMCBI3,  id_ISALC_s  )
       ENDIF
       C(ind_BrSALA) = REAL( Pos( id_MAMBR1 ), kind=KIND(C) )
       C(ind_BrSALC) = REAL( Pos( id_MAMBR3 ), kind=KIND(C) )
       C(ind_ISALA)  = REAL( Pos( id_MAMI1  ), kind=KIND(C) )
       C(ind_ISALC)  = REAL( Pos( id_MAMI3  ), kind=KIND(C) )
    ENDIF

    ! FAB (devnotes 11.25.28): sea-salt alkalinity SALAAL/SALCAL from MOSAIC
    ! CaCO3 (sea-salt share, MAM_SSAlk), troposphere only. C is set in STD
    ! tracer units so that fullchem_ConvertAlkToEquiv (x MW x 7e-5) yields
    ! exactly the MAM equivalents. The only KPP sink is K_MT(1,4) (SO2 + O3);
    ! the SO4 it makes goes to MAM through PSO4SS_RATE (-dSALAAL/2), and
    ! MOSAIC then titrates the CaCO3 by itself (ion balance at the next
    ! call), so nothing is returned in MAM_KPP_Shadow_Out. The copy-back
    ! leaves the post-KPP shadow in the STD SALAAL/SALCAL tracers.
    ! Hardwired 11.29 (former switch mam_ssalk_shadow).
    IF ( State_Met%InTroposphere(I,J,L) ) THEN
       CALL MAM_SSAlk( State_Chm, I, J, L, 1, alk, falk )
       C(ind_SALAAL) = REAL( alk / ( MW(ind_SALAAL) * 7.0e-5_fp ), kind=KIND(C) )
       CALL MAM_SSAlk( State_Chm, I, J, L, 2, alk, falk )
       C(ind_SALCAL) = REAL( alk / ( MW(ind_SALCAL) * 7.0e-5_fp ), kind=KIND(C) )
    ENDIF

CONTAINS

    ! Non-negative concentration of GC species id in box (I,J,L); 0 if absent
    REAL(fp) FUNCTION Pos( id )
       INTEGER, INTENT(IN) :: id
       Pos = 0.0_fp
       IF ( id > 0 ) Pos = MAX( State_Chm%Species(id)%Conc(I,J,L), 0.0_fp )
    END FUNCTION Pos

    ! FAB (devnotes 11.27): passenger (interstitial id_int + cloud-borne id_cb)
    ! still empty (below 1e-6 of the STD tracer, i.e. background only) ->
    ! interstitial passenger = STD tracer value. Same units (molec/cm3 here).
    SUBROUTINE Init_From_STD( id_int, id_cb, id_std )
       INTEGER, INTENT(IN) :: id_int, id_cb, id_std
       REAL(fp) :: std
       IF ( id_int <= 0 .OR. id_std <= 0 ) RETURN
       std = Pos( id_std )
       IF ( std <= 0.0_fp ) RETURN
       IF ( Pos( id_int ) + Pos( id_cb ) < 1.0e-6_fp * std ) &
          State_Chm%Species(id_int)%Conc(I,J,L) = std
    END SUBROUTINE Init_From_STD

END SUBROUTINE MAM_KPP_Shadow_In

!------------------------------------------------------------------------------
! !IROUTINE: MAM_KPP_Shadow_Out
!
! !DESCRIPTION: FAB (MAM-decouple-std, Step 3). Called per grid box in
!  fullchem_mod.F90 after a successful KPP integration and after C has been
!  copied back to State_Chm%Species. Returns the KPP change of the shadowed
!  species to MAM:
!     dCl_fine   = C(SALACL) - C_before_integrate(SALACL)
!     dCl_coarse = C(SALCCL) - C_before_integrate(SALCCL)
!  dCl_fine is distributed over accumulation + Aitken Cl- in proportion to
!  their pre-KPP amounts (a pure loss can never drive a mode negative);
!  if there is no pre-existing Cl-, a gain goes to the accumulation mode.
!  Note: the STD SALACL/SALCCL tracers are overwritten by the copy-back with
!  the post-KPP shadow values, i.e. they become a copy of MAM Cl-.
!  FAB (strat gate, 2026-09-18): tropospheric boxes only, like NIT/NITs.
!
!  FAB (MAM-decouple-std, Step 3b). Same for NIT/NITs -> MAM NO3-, in
!  tropospheric boxes only.  The gate must be identical to the one in
!  MAM_KPP_Shadow_In: where the shadow was not applied, C_before holds the STD
!  value and the difference is meaningless for MAM.
!------------------------------------------------------------------------------
SUBROUTINE MAM_KPP_Shadow_Out( I, J, L, State_Chm, State_Met, C_before )

    USE gckpp_Global,     ONLY : C
    USE gckpp_Parameters, ONLY : ind_SALACL, ind_SALCCL
    USE gckpp_Parameters, ONLY : ind_NIT,    ind_NITs
    USE gckpp_Parameters, ONLY : ind_BrSALA, ind_BrSALC, ind_ISALA, ind_ISALC   ! FAB 11.27
    USE State_Chm_Mod,    ONLY : ChmState
    USE State_Met_Mod,    ONLY : MetState
    USE Mam_Gc_Access_Mod, ONLY : MAM_CldHalCB   ! FAB 11.25.31

    INTEGER,        INTENT(IN)    :: I, J, L
    TYPE(ChmState), INTENT(INOUT) :: State_Chm
    TYPE(MetState), INTENT(IN)    :: State_Met
    REAL(KIND=KIND(C)), INTENT(IN) :: C_before(:)   ! KPP C before Integrate

    ! FAB (MAM-decouple-std, strat gate): troposphere only, same gate as
    ! MAM_KPP_Shadow_In
    IF ( lshadow_cl .AND. State_Met%InTroposphere(I,J,L) ) THEN
       IF ( MAM_CldHalCB() ) THEN
          ! FAB (devnotes 11.25.31): the in-cloud halogen paths read the cloud-
          ! borne Cl-, but KPP takes their loss (with the clear-sky one) from
          ! the interstitial shadow. The change is shared over interstitial +
          ! cloud-borne Cl- in proportion to the pre-KPP amounts (no path split
          ! is available after KPP; a loss cannot drive a pool negative).
          CALL Shadow_Distribute( I, J, L, State_Chm,                        &
                  (/ id_MAMCL1, id_MAMCL2, id_MAMCBCL1, id_MAMCBCL2 /),      &
                  REAL( C(ind_SALACL) - C_before(ind_SALACL), fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm,                        &
                  (/ id_MAMCL3, id_MAMCBCL3 /),                              &
                  REAL( C(ind_SALCCL) - C_before(ind_SALCCL), fp ) )
       ELSE
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMCL1, id_MAMCL2 /), &
                                  REAL( C(ind_SALACL) - C_before(ind_SALACL), fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMCL3 /),            &
                                  REAL( C(ind_SALCCL) - C_before(ind_SALCCL), fp ) )
       ENDIF
    ENDIF

    ! Step 3b: nitrate, troposphere only (same gate as MAM_KPP_Shadow_In)
    IF ( lshadow_no3 .AND. State_Met%InTroposphere(I,J,L) ) THEN
       CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMNO31, id_MAMNO32 /), &
                               REAL( C(ind_NIT)  - C_before(ind_NIT),  fp ) )
       CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMNO33 /),             &
                               REAL( C(ind_NITs) - C_before(ind_NITs), fp ) )
    ENDIF

    ! FAB (devnotes 11.27): halide passengers, troposphere only (same gate as
    ! Shadow_In). Same convention as Cl-: the KPP change goes to the pools in
    ! proportion to their pre-KPP amounts (interstitial, + cloud-borne when the
    ! cloud halides read the cloud-borne pool); a gain on empty pools goes to
    ! the interstitial passenger. Then the STD copies are zeroed (no parallel
    ! pool, same reason as NIT/SALACL below).
    IF ( State_Met%InTroposphere(I,J,L) ) THEN   ! passengers hardwired 11.31
       IF ( MAM_CldHalCB() ) THEN
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMBR1, id_MAMCBBR1 /), &
                                  REAL( C(ind_BrSALA) - C_before(ind_BrSALA), fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMBR3, id_MAMCBBR3 /), &
                                  REAL( C(ind_BrSALC) - C_before(ind_BrSALC), fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMI1,  id_MAMCBI1  /), &
                                  REAL( C(ind_ISALA)  - C_before(ind_ISALA),  fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMI3,  id_MAMCBI3  /), &
                                  REAL( C(ind_ISALC)  - C_before(ind_ISALC),  fp ) )
       ELSE
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMBR1 /),             &
                                  REAL( C(ind_BrSALA) - C_before(ind_BrSALA), fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMBR3 /),             &
                                  REAL( C(ind_BrSALC) - C_before(ind_BrSALC), fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMI1 /),              &
                                  REAL( C(ind_ISALA)  - C_before(ind_ISALA),  fp ) )
          CALL Shadow_Distribute( I, J, L, State_Chm, (/ id_MAMI3 /),              &
                                  REAL( C(ind_ISALC)  - C_before(ind_ISALC),  fp ) )
       ENDIF
       IF ( id_BrSALA_s > 0 ) State_Chm%Species(id_BrSALA_s)%Conc(I,J,L) = 0.0_fp
       IF ( id_BrSALC_s > 0 ) State_Chm%Species(id_BrSALC_s)%Conc(I,J,L) = 0.0_fp
       IF ( id_ISALA_s  > 0 ) State_Chm%Species(id_ISALA_s )%Conc(I,J,L) = 0.0_fp
       IF ( id_ISALC_s  > 0 ) State_Chm%Species(id_ISALC_s )%Conc(I,J,L) = 0.0_fp
    ENDIF

    ! FAB (devnotes 11.25.30, register #37): the copy-back has left the
    ! post-KPP shadow values in the STD tracers NIT/NITs/SALACL/SALCCL. They
    ! are advected tracers: kept, they leave the troposphere (advection, or a
    ! box turning stratospheric at a moving tropopause), where UCX adds NIT to
    ! HNO3 (CALC_STRAT_AER), KPP photolyses NITs and the halogen chemistry
    ! reads SALACL/SALCCL, while MAM still holds the same N/Cl -> duplication
    ! (Antarctic winter HNO3 x17-24 at the tropopause in C48 cc1h). The copies
    ! now exist only inside the KPP window: zero them here. Same gates as the
    ! deltas above, so stratospheric (UCX) values are untouched.
    IF ( lshadow_no3 .AND. State_Met%InTroposphere(I,J,L) ) THEN
       IF ( id_NIT_s  > 0 ) State_Chm%Species(id_NIT_s )%Conc(I,J,L) = 0.0_fp
       IF ( id_NITs_s > 0 ) State_Chm%Species(id_NITs_s)%Conc(I,J,L) = 0.0_fp
    ENDIF
    IF ( lshadow_cl .AND. State_Met%InTroposphere(I,J,L) ) THEN
       IF ( id_SALACL_s > 0 ) State_Chm%Species(id_SALACL_s)%Conc(I,J,L) = 0.0_fp
       IF ( id_SALCCL_s > 0 ) State_Chm%Species(id_SALCCL_s)%Conc(I,J,L) = 0.0_fp
    ENDIF

    ! FAB (devnotes 11.34.5): SO4s is a pure KPP product (K_MT(4), SALCAL +
    ! O3 + SO2) and is never read back: the coarse sea-salt sulfate reaches MAM
    ! through PSO4SS_RATE (from the SALAAL/SALCAL change, fullchem_mod). Kept,
    ! the STD copy only accumulates in the troposphere (no deposition since
    ! hwK3) and enters the KPP error control (hwK3 vs hwK2 not bit-for-bit).
    ! Zero it after every tropospheric KPP step, same gate as the shadows.
    IF ( State_Met%InTroposphere(I,J,L) ) THEN
       IF ( id_SO4s_s > 0 ) State_Chm%Species(id_SO4s_s)%Conc(I,J,L) = 0.0_fp
    ENDIF

END SUBROUTINE MAM_KPP_Shadow_Out

!------------------------------------------------------------------------------
! FAB (devnotes 11.25.30): called by fullchem_mod after the chemistry grid loop;
! from the next step on, STD NIT/NITs found in tropospheric boxes are
! stratospheric nitrogen and go to HNO3 (MAM_KPP_Shadow_In).
!------------------------------------------------------------------------------
SUBROUTINE MAM_KPP_Shadow_Started()
    shadowStarted = .TRUE.
END SUBROUTINE MAM_KPP_Shadow_Started

!------------------------------------------------------------------------------
! FAB (MAM-decouple-std, Step 3): add delta [molec/cm3] to the MAM tracers
! ids(:) (GC species indices, -1 = absent) in proportion to their current
! (non-negative) amounts; if they are all zero and delta > 0, put it in ids(1).
!------------------------------------------------------------------------------
SUBROUTINE Shadow_Distribute( I, J, L, State_Chm, ids, delta )

    USE State_Chm_Mod, ONLY : ChmState

    INTEGER,        INTENT(IN)    :: I, J, L
    TYPE(ChmState), INTENT(INOUT) :: State_Chm
    INTEGER,        INTENT(IN)    :: ids(:)
    REAL(fp),       INTENT(IN)    :: delta

    INTEGER  :: k, id
    REAL(fp) :: tot, x

    IF ( delta == 0.0_fp ) RETURN

    tot = 0.0_fp
    DO k = 1, SIZE( ids )
       IF ( ids(k) <= 0 ) CYCLE
       tot = tot + MAX( State_Chm%Species(ids(k))%Conc(I,J,L), 0.0_fp )
    END DO

    IF ( tot > 0.0_fp ) THEN
       DO k = 1, SIZE( ids )
          id = ids(k)
          IF ( id <= 0 ) CYCLE
          x = MAX( State_Chm%Species(id)%Conc(I,J,L), 0.0_fp )
          State_Chm%Species(id)%Conc(I,J,L) = MAX( x + delta * x / tot, 0.0_fp )
       END DO
    ELSE IF ( delta > 0.0_fp ) THEN
       id = ids(1)
       State_Chm%Species(id)%Conc(I,J,L) = State_Chm%Species(id)%Conc(I,J,L) + delta
    ENDIF

END SUBROUTINE Shadow_Distribute

!------------------------------------------------------------------------------
! FAB (devnotes 11.27): MAM q index of a passenger species type ('bromide',
! 'iodide') in mode m; -1 if the mode does not carry it.
!------------------------------------------------------------------------------
INTEGER FUNCTION Passenger_Ptr( m, typename )
    USE modal_aero_data, ONLY : nspec_amode, lmassptr_amode, lspectype_amode, &
                                specname_amode
    INTEGER,          INTENT(IN) :: m
    CHARACTER(LEN=*), INTENT(IN) :: typename
    INTEGER :: l
    Passenger_Ptr = -1
    IF ( m <= 0 ) RETURN
    DO l = 1, nspec_amode(m)
       IF ( TRIM( specname_amode( lspectype_amode(l,m) ) ) == TRIM( typename ) ) THEN
          Passenger_Ptr = lmassptr_amode(l,m)
          RETURN
       ENDIF
    END DO
END FUNCTION Passenger_Ptr




!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !ROUTINE: aero_drydep
!
! !DESCRIPTION: Subroutine AERO\_DRYDEP removes size-resolved aerosol number
!  and mass by dry deposition.  The deposition velocities are calcualted from
!  drydep_mod.f and only aerosol number NK01-NK30 are really treated as dry
!  depositing species while each of the mass species are depositing accordingly
!  with number.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE MAM_SETTL( Input_Opt,  State_Chm, State_Diag, &
                          State_Grid, State_Met, RC )
!
! !USES:
!
    USE ErrCode_Mod
    USE ERROR_MOD
    USE Input_Opt_Mod,      ONLY : OptInput
    USE PhysConstants,      ONLY : g0
    USE PhysConstants,      ONLY : AVO
    USE PRECISION_MOD
    USE Species_Mod,        ONLY : SpcConc
    USE State_Chm_Mod,      ONLY : ChmState
    USE State_Diag_Mod,     ONLY : DgnState
    USE State_Grid_Mod,     ONLY : GrdState
    USE State_Met_Mod,      ONLY : MetState
    USE TIME_MOD,           ONLY : GET_TS_CHEM
    USE modal_aero_data,    ONLY : alnsg_amode   ! FAB 11.25.29

    IMPLICIT NONE
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput), INTENT(IN)    :: Input_Opt   ! Input Options object
    TYPE(GrdState), INTENT(IN)    :: State_Grid  ! Grid State object
    TYPE(MetState), INTENT(IN)    :: State_Met   ! Meteorology State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState), INTENT(INOUT) :: State_Chm   ! Chemistry State object
    TYPE(DgnState), INTENT(INOUT) :: State_Diag  ! Diagnostics State object

! !OUTPUT PARAMETERS:
!
    INTEGER,        INTENT(OUT)   :: RC          ! Success or failure?
!
! !REVISION HISTORY:
!  22 Jul 2007 - Win T. - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:


! !LOCAL VARIABLES:
!
    ! SAVEd scalars
    LOGICAL,  SAVE     :: DOSETTLING = .True.
    LOGICAL,  SAVE     :: FIRST      = .TRUE.

    ! Scalars
    INTEGER            :: I,      J,        L,    n      
    REAL(fp)           :: DTCHEM, AREA_CM2, FLUX,  X,    Y
    REAL(fp)           :: DEN,   DP,   PDP
    REAL(fp)           :: TEMP,   P,        CONST, SLIP, VISC
    REAL(fp)           :: DELZ,   DELZ1,    TOT1,  TOT2

    ! Strings
    CHARACTER(LEN=255) :: LOC, MSG

    ! Arrays
    REAL(fp)           :: TC(State_Grid%NZ)
    REAL(fp)           :: TC0(State_Grid%NZ)
    REAL(fp)           :: VTS(State_Grid%NZ) ! Settling V [m/s]

    ! Pointers
    TYPE(SpcConc), POINTER  :: Spc     (:      )
    REAL(fp),      POINTER  :: BXHEIGHT(:,:,:  )
    REAL(fp),      POINTER  :: T       (:,:,:  )

    !=================================================================
    ! MAM_SETTL begins here!
    !=================================================================

    ! DTCHEM is the chemistry timestep in seconds
    DTCHEM    = GET_TS_CHEM()

    ! Initialize pointers
    Spc      => State_Chm%Species
    BXHEIGHT => State_Met%BXHEIGHT
    T        => State_Met%T

    !---------- GRAVITATIONAL SETTLING -------------
    !/ma
    ! First calculate vertical movement and removal by
    ! gravitational settling
    !
    ! Clarify units:
    !
    !      v_settling = rho   * Dp**2  *  g    *  C
    !                  -----------------------------
    !                   18    *  visc
    ! [units]
    !         m/s    = kg/m^3 *  m^2   * m/s^2  * -
    !                  -----------------------------
    !                    -    * kg/m/s
    !
    ! NOTES:
    ! (1 ) Pa s = kg/m/s
    ! (2 ) Slip correction factor is unitless, however, the
    !      equation from Hinds' Aerosol Technology that is
    !      a function of P and Dp needs the correct units
    !      P [=] kPa and Dp [=] um


    IF ( DOSETTLING ) THEN

       !$OMP PARALLEL DO       &
       !$OMP DEFAULT( SHARED ) &
       !$OMP PRIVATE( N, I, J, DP, DEN, CONST, L, P, TEMP )   &
       !$OMP PRIVATE( PDP, SLIP, VISC, VTS, JC, ID, TC0, TC )   &
       !$OMP PRIVATE( DELZ, DELZ1, AREA_CM2, TOT1, TOT2, FLUX ) &
       !$OMP SCHEDULE( DYNAMIC )
       DO I = 1, State_Grid%NX
       DO J = 1, State_Grid%NY
       DO n = 1 , size(mamgc)

          ! CB species are not gravitationally settled here: they have no
          ! surface sink in this routine (Is_DryDep=false by design), and
          ! their removal is handled exclusively by stratiform rainout in
          ! wetscav_mod.F90. Settling them anyway drains mass into a
          ! sink-less L=1, producing unbounded fake accumulation there.
          IF (mamgc(n)%iscb) CYCLE

          DO L = 1, State_Grid%NZ
             
               IF(mamgc(n)%isnum) THEN
                   DP =State_Chm%GCMAM(mamgc(n)%ModId)  &
                                          %nuwetrad(I,J,L)*2.D6 ![=] um
               ELSE
                   DP  = State_Chm%GCMAM(mamgc(n)%ModId)  &
                                          %wetrad(I,J,L)*2.D6 ![=] um
               END IF
                   DEN   = State_Chm%GCMAM(mamgc(n)%ModId)  &
                                           %aerdens(I,J,L)

               CONST = DEN *  (DP*1.d-6)**2.d0 * g0 / 18.d0
             ! Get P [kPa], T [K], and P*DP
             ! Use moist pressure for mean free path (ewl, 3/2/2015)
               P    = State_Met%PMID(I,J,L) * 0.1d0  ![=] kPa
               TEMP = T(I,J,L)          ![=] K
               PDP  = P * DP

             !=====================================================
             ! # air molecule number density
             ! num = P * 1d3 * 6.023d23 / (8.314 * Temp)
             !
             ! # gas mean free path
             ! lamda = 1.d6 /
             !     &   ( 1.41421 * num * 3.141592 * (3.7d-10)**2 )
             !
             ! # Slip correction
             ! Slip = 1. + 2. * lamda * (1.257 + 0.4 *
             !      &  exp( -1.1 * Dp / (2. * lamda))) / Dp
             !=====================================================
             ! NOTE, Slip correction factor calculations following
             !       Seinfeld, pp464 which is thought to be more
             !       accurate but more computation required.
             !=====================================================

             ! Slip correction factor as function of (P*dp)
             SLIP = 1d0 + ( 15.60d0 + 7.0d0 * EXP(-0.059d0*PDP) ) / PDP

             !=====================================================
             ! NOTE, Eq) 3.22 pp 50 in Hinds (Aerosol Technology)
             ! which produce slip correction factor with small
             ! error compared to the above with less computation.
             !=====================================================

             ! Viscosity [Pa s] of air as a function of temp (K)
             ! Sutherland eqn. (ref. pp 25 in Hinds (Aerosol Technology)
             VISC = 1.458d-6 * (TEMP)**(1.5d0) / ( TEMP + 110.4d0 )

             ! Settling velocity [m/s]
             ! FAB (devnotes 11.25.29): x exp(2 ln^2 sigma), the lognormal
             ! dispersion factor (E3SM modal_aero_depvel_part): DP is the
             ! moment median (number or volume), but the moment-weighted
             ! mean of D^2 is DP^2 exp(2 ln^2 sigma) (x2.0 at sigma 1.8).
             VTS(L) = CONST * SLIP / VISC                                     &
                    * EXP( 2.0_fp * alnsg_amode(mamgc(n)%ModId)**2 )

             ! Method is to solve bidiagonal matrix
             ! which is implicit and first order accurate in Z

             TC0(L) = Spc(mamgc(n)%gcind)%Conc(I,J,L)
             TC(L)  = TC0(L)
          ENDDO  !L-loop

          ! We know the boundary condition at L = MaxChemLev, the top of the
          ! loop below (as STD Wet_Settling/GRAV_SETTLING/DRY_SETTLING).
          ! FAB (devnotes 11.29, register #53): was L = NZ (a test line), so
          ! level NZ lost its flux to nowhere, levels MaxChemLev..NZ-1 were not
          ! settled and level MaxChemLev-1 received a flux from a level never
          ! decremented (spurious source). Above MaxChemLev: no settling.
          L     = State_Grid%MaxChemLev
          DELZ  = BXHEIGHT(I,J,L)           ![=] meter, model top
          TC(L) = TC(L) / ( 1.d0 + DTCHEM * VTS(L) / DELZ )

          DO L = State_Grid%MaxChemLev-1, 2, -1
                DELZ  = BXHEIGHT(I,J,L)
                DELZ1 = BXHEIGHT(I,J,L+1)
                TC(L) = 1.d0 / &
                      ( 1.d0   + DTCHEM * VTS(L)   / DELZ ) * &
                      ( TC(L)  + DTCHEM * VTS(L+1) / DELZ1  *  TC(L+1) )
          ENDDO

          ! Surface layer: only receive the settling flux from L=2, with
          ! no additional removal term here -- actual surface deposition
          ! is handled separately by the standard dry deposition scheme
          ! (drydep_mod.F90 / mixing_mod.F90), which already includes a
          ! gravitational settling contribution to Vd. Removing mass here
          ! too would double-count that surface loss.
          DELZ1   = BXHEIGHT(I,J,2)
          TC(1)   = TC(1) + DTCHEM * VTS(2) / DELZ1 * TC(2)

          DO L = 1, State_Grid%NZ
                Spc(mamgc(n)%gcind)%Conc(I,J,L) = TC(L)
          ENDDO

       ENDDO  ! MAMGC species (transported MAM species) 
       ENDDO  ! I-loop
       ENDDO  ! J-loop
       !$OMP END PARALLEL DO
  
    ENDIF  ! DOSETTLING

END SUBROUTINE MAM_SETTL

!---------------------------------------------------------------------------------------------

SUBROUTINE Set_MAM_Diagnostic( Input_Opt,  State_Chm, State_Diag, &
                                     State_Grid, State_Met, RC )
USE ErrCode_Mod
USE Input_Opt_Mod,  ONLY : OptInput
    USE Species_Mod,    ONLY : Species, SpcConc
    USE State_Chm_Mod,  ONLY : ChmState
    USE State_Diag_Mod, ONLY : DgnState
    USE State_Diag_Mod, ONLY : nMamComp          ! FAB 11.32
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Met_Mod,  ONLY : MetState
    USE modal_aero_data, ONLY : alnsg_amode      ! FAB 11.32
!
! !INPUT PARAMETERS:
!
    TYPE(OptInput),   INTENT(IN)    :: Input_Opt   ! Input Options object
    TYPE(GrdState),   INTENT(IN)    :: State_Grid  ! Grid State object
    TYPE(MetState),   INTENT(IN)    :: State_Met   ! Meteorology State object
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(ChmState),   INTENT(INOUT) :: State_Chm   ! Chemistry State object
    TYPE(DgnState),   INTENT(INOUT) :: State_Diag  ! Diagnostic State object
!
! !OUTPUT PARAMETERS:
!
    INTEGER,          INTENT(OUT)   :: RC          ! Success or failure?
!
! !LOCAL VARIABLES:
!
    ! SAVEd scalars
    ! Scalars
    INTEGER                  :: I, J, L, M, iSlot
    ! FAB (devnotes 11.32): PM by lognormal cut
    INTEGER                  :: K
    LOGICAL                  :: doPM
    REAL(fp)                 :: fcut(4,2), pm(nMamComp,2), cm
    REAL(fp),      PARAMETER :: Dcut(2) = (/ 2.5e-6_fp, 10.0e-6_fp /)   ! dry diameter [m]
    ! Strings
    CHARACTER(LEN=255)       :: ThisLoc
    CHARACTER(LEN=512)       :: ErrMsg
    ! Convert [kg/m3] to [ug/m3]
    REAL(fp),      PARAMETER :: kgm3_to_ugm3 = 1.0e+9_fp
! Initialize
    RC       = GC_SUCCESS
    ErrMsg   = ''
    ThisLoc  = ' -> at Set_AerMass_Diagnostic (in module GeosCore/aerosol_mod.F90)'
    doPM = ( State_Diag%Archive_MamPM25 .OR. State_Diag%Archive_MamPM10 .OR.  &
             State_Diag%Archive_MamF25  .OR. State_Diag%Archive_MamF10 )
    !$OMP PARALLEL DO         &
    !$OMP DEFAULT( SHARED   ) &
    !$OMP PRIVATE( I, J, L, M, iSlot, K, fcut, pm, cm )
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX
! Start with state_chm%GCMAM diag     

      !----------------------------------------------------------------------
      ! FAB (devnotes 11.32): PM2.5 / PM10 by component. For each interstitial
      ! mode the dry mass fraction below the cut diameter Dc of a lognormal
      ! volume distribution, f = 0.5 erfc( ln(Dvm/Dc) / (sqrt(2) ln sg) ), with
      ! Dvm = 2 dryrad (dry volume-median diameter, mam_driv ~L610). Cut on the
      ! DRY GEOMETRIC diameter (no water, no aerodynamic/density correction).
      ! Cloud-borne mass is not included: MamF25/MamF10 give the per-mode
      ! fractions to apply to the MAMCB* species offline.
      !----------------------------------------------------------------------
      IF ( doPM ) THEN
         fcut = 1.0_fp
         pm   = 0.0_fp
         DO m = 1, MIN( size(State_Chm%GCMAM), 4 )
            IF ( State_Chm%GCMAM(m)%dryrad(I,J,L) > 0.0_fp ) THEN
               DO K = 1, 2
                  fcut(m,K) = 0.5_fp * ERFC( LOG( 2.0_fp                       &
                              * State_Chm%GCMAM(m)%dryrad(I,J,L) / Dcut(K) )  &
                              / ( SQRT( 2.0_fp ) * alnsg_amode(m) ) )
               ENDDO
            ENDIF
            DO K = 1, nMamComp - 1
               cm = CompMass( m, K, I, J, L )
               pm(K,:)        = pm(K,:)        + cm * fcut(m,:)
               pm(nMamComp,:) = pm(nMamComp,:) + cm * fcut(m,:)
            ENDDO
            IF ( State_Diag%Archive_MamF25 ) THEN
               iSlot = State_Diag%Map_MamF25%id2slot(m)
               IF ( iSlot > 0 ) State_Diag%MamF25(I,J,L,iSlot) = fcut(m,1)
            ENDIF
            IF ( State_Diag%Archive_MamF10 ) THEN
               iSlot = State_Diag%Map_MamF10%id2slot(m)
               IF ( iSlot > 0 ) State_Diag%MamF10(I,J,L,iSlot) = fcut(m,2)
            ENDIF
         ENDDO
         DO K = 1, nMamComp
            IF ( State_Diag%Archive_MamPM25 ) THEN
               iSlot = State_Diag%Map_MamPM25%id2slot(K)
               IF ( iSlot > 0 ) State_Diag%MamPM25(I,J,L,iSlot) = pm(K,1) * kgm3_to_ugm3
            ENDIF
            IF ( State_Diag%Archive_MamPM10 ) THEN
               iSlot = State_Diag%Map_MamPM10%id2slot(K)
               IF ( iSlot > 0 ) State_Diag%MamPM10(I,J,L,iSlot) = pm(K,2) * kgm3_to_ugm3
            ENDIF
         ENDDO
      ENDIF
    
! modal
      IF ( State_Diag%Archive_MamNu ) THEN
          DO m = 1, size(State_Chm%GCMAM)
            iSlot = State_Diag%Map_MamNu%id2slot(m)
            IF (iSlot > 0)  &
            State_Diag%MamNu(I,J,L,iSlot) = State_Chm%GCMAM(m)%Nu(I,J,L) * 1.0e-6_fp !#m-3 to #cm-3
           END DO
      ENDIF
!now everything is set up to have modal species concentration diag as well
!total concentrations
      IF ( State_Diag%Archive_MamSO4Mass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamSO4Mass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lso4) &
                   State_Diag%MamSO4Mass(I,J,L,iSlot) = State_Chm%GCMAM(m)%so4(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamBCMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamBCMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lbc) &
                   State_Diag%MamBCMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%bc(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamPOMMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamPOMMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lpom) &
                   State_Diag%MamPOMMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%pom(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamSOAMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamSOAMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lsoa) &
                   State_Diag%MamSOAMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%soa(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamSSLTMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamSSLTMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lsslt) &
                   State_Diag%MamSSLTMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%sslt(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamDUSTMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamDUSTMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%ldust) &
                   State_Diag%MamDUSTMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%dust(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamNH4Mass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamNH4Mass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lnh4) &
                   State_Diag%MamNH4Mass(I,J,L,iSlot) = State_Chm%GCMAM(m)%nh4(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamNO3Mass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamNO3Mass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lno3) &
                   State_Diag%MamNO3Mass(I,J,L,iSlot) = State_Chm%GCMAM(m)%no3(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamCAMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamCAMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lca) &
                   State_Diag%MamCAMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%ca(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamCO3Mass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamCO3Mass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lco3) &
                   State_Diag%MamCO3Mass(I,J,L,iSlot) = State_Chm%GCMAM(m)%co3(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamCLMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamCLMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lcl) &
                   State_Diag%MamCLMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%cl(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamBRMass ) THEN   ! FAB 11.27
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamBRMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lbr) &
                   State_Diag%MamBRMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%br(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamIMass ) THEN    ! FAB 11.27
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamIMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%li) &
                   State_Diag%MamIMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%i(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF
      IF ( State_Diag%Archive_MamMOMMass ) THEN
           DO m = 1, size(State_Chm%GCMAM)
               iSlot = State_Diag%Map_MamMOMMass%id2slot(m)
               IF (iSlot > 0 .AND. State_Chm%GCMAM(m)%lmom) &
                   State_Diag%MamMOMMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%mom(I,J,L) * kgm3_to_ugm3
           END DO
      ENDIF

  IF ( State_Diag%Archive_MamWATMass ) THEN
       DO m = 1, size(State_Chm%GCMAM)
           iSlot = State_Diag%Map_MamWATMass%id2slot(m)
           IF (iSlot > 0) &
               State_Diag%MamWATMass(I,J,L,iSlot) = State_Chm%GCMAM(m)%aerwat(I,J,L) * kgm3_to_ugm3
       END DO
  ENDIF

     IF ( State_Diag%Archive_Mamwetrad ) THEN
         DO m = 1, size(State_Chm%GCMAM)
             iSlot = State_Diag%Map_Mamwetrad%id2slot(m)
             IF (iSlot > 0) &
                 State_Diag%Mamwetrad(I,J,L,iSlot) = State_Chm%GCMAM(m)%wetrad(I,J,L)
         END DO
     ENDIF

      IF ( State_Diag%Archive_Mamdryrad ) THEN
          DO m = 1, size(State_Chm%GCMAM)
              iSlot = State_Diag%Map_Mamdryrad%id2slot(m)
              IF (iSlot > 0) &
                  State_Diag%Mamdryrad(I,J,L,iSlot) = State_Chm%GCMAM(m)%dryrad(I,J,L)
          END DO
      ENDIF

      IF ( State_Diag%Archive_Mamhygro ) THEN
          DO m = 1, size(State_Chm%GCMAM)
              iSlot = State_Diag%Map_Mamhygro%id2slot(m)
              IF (iSlot > 0) &
                  State_Diag%Mamhygro(I,J,L,iSlot) = State_Chm%GCMAM(m)%hygro(I,J,L)
          END DO
      ENDIF

      IF ( State_Diag%Archive_MamPH ) THEN
          DO m = 1, size(State_Chm%GCMAM)
              iSlot = State_Diag%Map_MamPH%id2slot(m)
              IF (iSlot > 0) &
                  State_Diag%MamPH(I,J,L,iSlot) = State_Chm%GCMAM(m)%hplus(I,J,L)
          END DO
      ENDIF
! aerosol optical properties

        ! modal
      IF ( State_Diag%Archive_MamTauxarv ) THEN
          DO m = 1, size(State_Chm%GCMAM)
            iSlot = State_Diag%Map_MamTauxarv%id2slot(m)
            IF (iSlot > 0)  &
            State_Diag%MamTauxarv(I,J,L,iSlot) = State_Chm%GCMAM(m)%tauxar(I,J,L,10) !visible band
           END DO
      ENDIF
      IF ( State_Diag%Archive_Mamssav ) THEN
          DO m = 1, size(State_Chm%GCMAM)
            iSlot = State_Diag%Map_Mamssav%id2slot(m)
            IF (iSlot > 0)  &
            State_Diag%Mamssav(I,J,L,iSlot) = State_Chm%GCMAM(m)%ssa(I,J,L,10) !visible band
           END DO
      ENDIF
      IF ( State_Diag%Archive_Mamgv ) THEN
          DO m = 1, size(State_Chm%GCMAM)
            iSlot = State_Diag%Map_Mamgv%id2slot(m)
            IF (iSlot > 0)  &
            State_Diag%Mamgv(I,J,L,iSlot) = State_Chm%GCMAM(m)%g(I,J,L,10) !visible band
           END DO
      ENDIF

   ENDDO
   ENDDO
   ENDDO

CONTAINS

   ! FAB (devnotes 11.32): dry mass [kg m-3] of component K (order of
   ! State_Diag_Mod MamCompName, without TOT) in mode m at (I,J,L)
   REAL(fp) FUNCTION CompMass( m, K, I, J, L )
      INTEGER, INTENT(IN) :: m, K, I, J, L
      CompMass = 0.0_fp
      ASSOCIATE( G => State_Chm%GCMAM(m) )
      SELECT CASE( K )
         CASE( 1  ); IF ( G%lso4  ) CompMass = G%so4 (I,J,L)
         CASE( 2  ); IF ( G%lno3  ) CompMass = G%no3 (I,J,L)
         CASE( 3  ); IF ( G%lnh4  ) CompMass = G%nh4 (I,J,L)
         CASE( 4  ); IF ( G%lcl   ) CompMass = G%cl  (I,J,L)
         CASE( 5  ); IF ( G%lsslt ) CompMass = G%sslt(I,J,L)
         CASE( 6  ); IF ( G%ldust ) CompMass = G%dust(I,J,L)
         CASE( 7  ); IF ( G%lca   ) CompMass = G%ca  (I,J,L)
         CASE( 8  ); IF ( G%lco3  ) CompMass = G%co3 (I,J,L)
         CASE( 9  ); IF ( G%lbc   ) CompMass = G%bc  (I,J,L)
         CASE( 10 ); IF ( G%lpom  ) CompMass = G%pom (I,J,L)
         CASE( 11 ); IF ( G%lsoa  ) CompMass = G%soa (I,J,L)
         CASE( 12 ); IF ( G%lmom  ) CompMass = G%mom (I,J,L)
      END SELECT
      END ASSOCIATE
   END FUNCTION CompMass

END SUBROUTINE Set_MAM_Diagnostic
!EOC
!------------------------------------------------------------------------------
!                  GEOS-Chem Global Chemical Transport Model                  !
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: apply_rainout_eff
!
! !DESCRIPTION: Subroutine APPLY\_RAINOUT\_EFF multiplies the rainout fraction
!  computed by RAINOUT with the rainout efficiency for one of 3 temperature
!  ranges: (1) T < 237 K; (2) 237 K <= T < 258 K; (3) T > 258 K. The rainout
!  efficiencies for each aerosol species are defined in the species database
!  object (i.e. State\_Chm%SpcData(:)%Info).
!\\
!\\
!  This allows us to apply the impaction scavenging of certain aerosol species
!  (BC, dust, HNO3) as implemented by Qiaoqiao Wang, while also suppressing
!  rainout for other aerosol species.  The prior code achieved this by using
!  a large and confusing IF statement, whose logic was hard to understand.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE MAM_APPLY_RAINOUT_EFF( hygro, nudryrad, TK, SpcInfo, RainFrac )
!
! !USES:
!
    USE Species_Mod, ONLY : Species
!
! !INPUT PARAMETERS:
!
    REAL(fp),      INTENT(IN)    :: TK         ! Temperature [K]
    REAL(fp),      INTENT(IN)    :: hygro      ! mode hygroscopicity
    REAL(fp),      INTENT(IN)    :: nudryrad   ! number-mode dry radius [m]
    TYPE(Species), INTENT(IN)    :: SpcInfo    ! Species Database object
!
! !INPUT/OUTPUT PARAMETERS:
!
    REAL(fp),      INTENT(INOUT) :: RainFrac   ! Rainout fraction

! !REVISION HISTORY:
!  06 Jan 2015 - R. Yantosca - Initial version
!  See https://github.com/geoschem/geos-chem for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
!
! !LOCAL VARIABLES:
!
    REAL(fp) :: RainoutEff, dgn_dry, kappa_ref
    ! Kohler theory constants: A=(2.1e-9 m)^3, S_s=0.15% -> Ss2=(1.5e-3)^2
    REAL(fp), PARAMETER :: A3       = 9.261e-27_fp
    REAL(fp), PARAMETER :: Ss2      = 2.25e-6_fp
    REAL(fp), PARAMETER :: luo_norm = 153.5_fp

    Rainouteff = 0.0_fp

    IF ( TK < 237.0_fp ) THEN
       ! Pure ice regime: ice nucleation controls, kappa irrelevant.
       ! Retain empirical fixed values (Luo et al., 2020).
       SELECT CASE ( SpcInfo%MamModId )
         CASE (1)  ! Accumulation
           IF ( hygro > 0.5_fp ) THEN
             Rainouteff = 0.4_fp
           ELSE
             Rainouteff = 0.6_fp
           END IF
         CASE (2)  ! Aitken
           Rainouteff = 0.08_fp
         CASE (3)  ! Coarse (dust-dominated)
           IF ( hygro > 0.4_fp ) THEN
             Rainouteff = 0.4_fp
           ELSE
             Rainouteff = 1.0_fp
           END IF
         CASE (4)  ! Primary carbon (hydrophobic)
           Rainouteff = 0.5_fp
       END SELECT

    ELSE IF ( TK < 258.0_fp ) THEN
       ! Mixed-phase regime (237-258 K).
       ! Coarse (dust) and primary carbon: ice nucleation fraction from
       ! DeMott et al. (2015) via Luo et al. (2020). Primary carbon uses
       ! 50% of dust value (Luo et al., 2020).
       ! Accum and Aitken: CCN activation into supercooled liquid droplets
       ! still dominates -> kappa-based mapping, no Luo correction.
       SELECT CASE ( SpcInfo%MamModId )
         CASE (3)  ! Coarse: dust ice nucleation efficiency x Luo correction
           IF ( hygro > 0.4_fp ) THEN
             Rainouteff = 0.4_fp
           ELSE
             Rainouteff = 1.0_fp
           END IF
           Rainouteff = Rainouteff * &
              ( EXP( 0.46_fp * ( 273.16_fp - TK ) - 11.6_fp ) / luo_norm )
         CASE (4)  ! Primary carbon: 50% of dust ice nucleation fraction
           Rainouteff = 0.5_fp * &
              ( EXP( 0.46_fp * ( 273.16_fp - TK ) - 11.6_fp ) / luo_norm )
         CASE DEFAULT  ! Accum, Aitken: kappa-based liquid CCN activation
           dgn_dry   = nudryrad * 2.0_fp
           kappa_ref = 4.0_fp * A3 / ( 27.0_fp * dgn_dry**3 * Ss2 )
           Rainouteff = MIN( 1.0_fp, hygro / kappa_ref )
       END SELECT

    ELSE
       ! Warm liquid clouds (T >= 258 K): CCN activation controls.
       ! kappa_ref from Kohler theory at mode dry diameter and S_s=0.15%.
       ! Coarse mode: kappa_ref << kappa -> always activates.
       SELECT CASE ( SpcInfo%MamModId )
         CASE (3)
           Rainouteff = 1.0_fp
         CASE DEFAULT
           dgn_dry   = nudryrad * 2.0_fp
           kappa_ref = 4.0_fp * A3 / ( 27.0_fp * dgn_dry**3 * Ss2 )
           Rainouteff = MIN( 1.0_fp, hygro / kappa_ref )
       END SELECT

    END IF

    RainFrac = RainFrac * Rainouteff

  END SUBROUTINE MAM_APPLY_RAINOUT_EFF
SUBROUTINE MAM_OPT_to_RRTMG( Input_Opt,  State_Chm,  State_Diag, &
                                State_Grid, State_Met)

    USE State_Chm_Mod,  ONLY : ChmState
    USE State_Diag_Mod, ONLY : DgnState
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Met_Mod,  ONLY : MetState
    USE Input_Opt_Mod,  ONLY : OptInput
    USE mam_opt,        ONLY : mamoptdiag
    USE radconstants,   ONLY : nswbands, nlwbands
    USE physconst,      ONLY : rga
    USE precision_mod,  ONLY : f8

    ! =========================================================================
    ! Arguments
    ! =========================================================================
    TYPE(OptInput), INTENT(IN)    :: Input_Opt
    TYPE(GrdState), INTENT(IN)    :: State_Grid
    TYPE(ChmState), INTENT(INOUT) :: State_Chm
    TYPE(DgnState), INTENT(INOUT) :: State_Diag
    TYPE(MetState), INTENT(IN)    :: State_Met   ! FAB (#21): tropopause gate

    ! =========================================================================
    ! FAB : Here is the tricky part : MAM Species index mapping in RRTMG RTODAER,SSA,ASY  
    ! MAM species must be consistent with GC RRTMG standard aerosol species ordering and aggregation 
    ! see SPECMASK in rrtmg_rad_transfer. Here we calculate and pass directly the MAM modal mean 
    ! of each relevant species to the RT tables. To avoid multiple count in rrtmg_rad_trnsfer 
    ! when standard species are aggregated ( e.g 7 bins of dust,2 bins of SSALT, etc), we just 
    ! fill one of the index with MAM values and zero out the others.  
    ! Again see  SPECMASK definition  in rrtmg_rad_transfer.  
    ! =========================================================================
    !RTXX, MASK, IS index     MAM speices ( averaged over modes) 
    !  = 1                    ! Sulfate
    !  = 2                    ! Nitrate    (MOSAIC_SPECIES only)
    !  = 3                    ! Ammonium   (MOSAIC_SPECIES only)
    !  = 4                    ! Black carbon
    !  = 5                    ! Organic aerosol (here POM + SOA [+ MOM], revisit this equivalence)
    !  = 6-7                  ! Sea salt : only 6 filled
    !  = 10-16                ! Dust: only 10 filled
    !indices 8,9 corresponds to stratospheric aerosol : need more thoughts on that 
    !for now zeroed. Rq: MAM is active in stratosphere.  
    ! =========================================================================
    ! Local variables
    ! =========================================================================
    REAL(f8), POINTER :: RTODAER   (:,:,:,:,:)
    REAL(f8), POINTER :: RTSSAER   (:,:,:,:,:)
    REAL(f8), POINTER :: RTASYMAER (:,:,:,:,:)

    INTEGER  :: NBNDS, IB, IBX, IB_SW
    INTEGER  :: I, J, L, n, m, nmodes

    ! FAB (register #21): RT slots owned by UCX, not MAM. NRT = N+2 for N>1
    ! (aerosol_mod.F90:1551) and the strat types are N = NRHAER+1, NRHAER+2
    ! with NRHAER = 5, so SLA -> 8 and PSC -> 9.
    INTEGER, PARAMETER :: iRT_SLA = 8, iRT_PSC = 9

    ! Accumulators for bulk optical properties across modes (tau, tau*ssa, tau*ssa*g)
    ! Using explicit variables rather than filling RTODAER directly so we can
    ! normalise SSA and g correctly before storing.
    REAL(f8) :: tau_s, wa_s, ga_s     ! extinction, single-scatter, asymmetry accumulators
    REAL(f8) :: EXT_MIN               ! small number to avoid divide-by-zero

    PARAMETER ( EXT_MIN = 1.0e-40_f8 )

    ! =========================================================================
    ! Set up pointers and dimensions
    ! =========================================================================
    NBNDS  = nswbands + nlwbands   ! must match RRTMG configuration

    RTODAER    => State_Chm%Phot%RTODAER
    RTSSAER    => State_Chm%Phot%RTSSAER
    RTASYMAER  => State_Chm%Phot%RTASYMAER

    nmodes = SIZE( mamoptdiag )

    ! =========================================================================
    ! Loop over all RRTMG bands (LW first, then SW — skip LW here)
    ! =========================================================================
    DO IB = 1, NBNDS

       ! RRTMG waveband slots start after NWVAA0 standard wavelengths in GC arrays
       IBX = IB + State_Chm%Phot%NWVAA0

       IF ( IB > nlwbands ) THEN

          ! SW band index into mamoptdiag arrays (1-based)
          IB_SW = IB - nlwbands

          !$OMP PARALLEL DO                 &
          !$OMP DEFAULT( SHARED )           &
          !$OMP PRIVATE( I, J, L, n, m,    &
          !$OMP          tau_s, wa_s, ga_s )&
          !$OMP SCHEDULE( DYNAMIC )
          DO L = 1, State_Grid%NZ
          DO J = 1, State_Grid%NY
          DO I = 1, State_Grid%NX
             ! FAB (MAM-decouple-std, register #21): zero every RT slot MAM
             ! owns, but NOT 8 (SLA) and 9 (PSC). Those are the UCX
             ! stratospheric slots, filled by the RDAER loop that runs just
             ! before this call (aerosol_mod.F90, #else branch of the
             ! MODAL_AERO_4MODE_MOM guard). Zeroing the whole range here is
             ! what used to erase them, leaving RRTMG with no stratospheric
             ! aerosol at all while MAM's ungated stratosphere stood in for it
             ! (devnotes 11.14.2).
             RTODAER  (I,J,L,IBX,1:iRT_SLA-1)  =  0.0_f8
             RTSSAER  (I,J,L,IBX,1:iRT_SLA-1)  =  0.0_f8
             RTASYMAER(I,J,L,IBX,1:iRT_SLA-1)  =  0.0_f8
             RTODAER  (I,J,L,IBX,iRT_PSC+1:State_Chm%Phot%NASPECRAD) = 0.0_f8
             RTSSAER  (I,J,L,IBX,iRT_PSC+1:State_Chm%Phot%NASPECRAD) = 0.0_f8
             RTASYMAER(I,J,L,IBX,iRT_PSC+1:State_Chm%Phot%NASPECRAD) = 0.0_f8

             ! FAB (register #21): above the tropopause MAM contributes no
             ! optics -- UCX owns slots 8/9 there. Slots are already zeroed
             ! just above, so skipping the fill leaves MAM optically invisible
             ! aloft, consistent with #19 (het surfaces) and #20 (Fast-JX).
             IF ( State_Met%InStratMeso(I,J,L) ) CYCLE

             ! Linear column index used by mamoptdiag (pcols ordering)
             n = J + ( I - 1 ) * State_Grid%NY
             ! In order to use the existing GC/RRTMG interface, 
             ! Rad. Species are expected in the exact same order as set in
             ! Set_SpecMask from the GeosCore/rrtm_rad_transfer_mode.F90  
             ! ==============================================================
             ! IS = 1 : Sulfate
             ! ==============================================================
             tau_s = 0.0_f8 ;  wa_s = 0.0_f8 ;  ga_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_sulfate(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_sulfate(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_sulfate(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_sulfate(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_sulfate(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_sulfate(n,L,IB_SW)
             END DO
             ! Convert specific extinction (m2/kg air) -> AOD for the layer
             RTODAER  (I,J,L,IBX,1) = tau_s * physta%pdeldry(n,L) * rga
             RTSSAER  (I,J,L,IBX,1) = wa_s  / MAX( tau_s, EXT_MIN )
             RTASYMAER(I,J,L,IBX,1) = ga_s  / MAX( wa_s,  EXT_MIN )

#if ( ( defined MODAL_AERO_4MODE_MOM ) && ( defined MOSAIC_SPECIES ) )
             ! =============================================================
             ! IS = 2 : Nitrate  (MOSAIC_SPECIES only)
             ! =============================================================
             tau_s = 0.0_f8 ;  wa_s = 0.0_f8 ;  ga_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_no3(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_no3(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_no3(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_no3(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_no3(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_no3(n,L,IB_SW)
             END DO
             RTODAER  (I,J,L,IBX,2) = tau_s * physta%pdeldry(n,L) * rga
             RTSSAER  (I,J,L,IBX,2) = wa_s  / MAX( tau_s, EXT_MIN )
             RTASYMAER(I,J,L,IBX,2) = ga_s  / MAX( wa_s,  EXT_MIN )

             ! =============================================================
             ! IS = 3 : Ammonium  (MOSAIC_SPECIES only)
             ! =============================================================
             tau_s = 0.0_f8 ;  wa_s = 0.0_f8 ;  ga_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_nh4(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_nh4(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_nh4(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_nh4(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_nh4(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_nh4(n,L,IB_SW)
             END DO
             RTODAER  (I,J,L,IBX,3) = tau_s * physta%pdeldry(n,L) * rga
             RTSSAER  (I,J,L,IBX,3) = wa_s  / MAX( tau_s, EXT_MIN )
             RTASYMAER(I,J,L,IBX,3) = ga_s  / MAX( wa_s,  EXT_MIN )
#else
             ! Without MOSAIC_SPECIES, zero out NO3 and NH4 slots
             RTODAER  (I,J,L,IBX,3) = 0.0_f8
             RTSSAER  (I,J,L,IBX,3) = 0.0_f8
             RTASYMAER(I,J,L,IBX,3) = 0.0_f8
             RTODAER  (I,J,L,IBX,2) = 0.0_f8
             RTSSAER  (I,J,L,IBX,2) = 0.0_f8
             RTASYMAER(I,J,L,IBX,2) = 0.0_f8
#endif

             ! =============================================================
             ! IS = 4 : Black Carbon
             ! =============================================================
             tau_s = 0.0_f8 ;  wa_s = 0.0_f8 ;  ga_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_bc(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_bc(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_bc(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_bc(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_bc(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_bc(n,L,IB_SW)
             END DO
             RTODAER  (I,J,L,IBX,4) = tau_s * physta%pdeldry(n,L) * rga
             RTSSAER  (I,J,L,IBX,4) = wa_s  / MAX( tau_s, EXT_MIN )
             RTASYMAER(I,J,L,IBX,4) = ga_s  / MAX( wa_s,  EXT_MIN )

             ! =============================================================
             ! IS = 5 : Organic Aerosol  (POM + SOA + MOM if available)
             ! All sub-types are aggregated before normalization so that the
             ! bulk SSA and g are extinction-weighted correctly.
             ! =============================================================
             tau_s = 0.0_f8 ;  wa_s = 0.0_f8 ;  ga_s = 0.0_f8
             DO m = 1, nmodes
                ! POM
                tau_s = tau_s + mamoptdiag(m)%vext_pom(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_pom(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_pom(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_pom(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_pom(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_pom(n,L,IB_SW)
                ! SOA
                tau_s = tau_s + mamoptdiag(m)%vext_soa(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_soa(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_soa(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_soa(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_soa(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_soa(n,L,IB_SW)
                ! MOM (marine organic matter) 
                tau_s = tau_s + mamoptdiag(m)%vext_mom(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_mom(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_mom(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_mom(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_mom(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_mom(n,L,IB_SW)
             END DO
             RTODAER  (I,J,L,IBX,5) = tau_s * physta%pdeldry(n,L) * rga
             RTSSAER  (I,J,L,IBX,5) = wa_s  / MAX( tau_s, EXT_MIN )
             RTASYMAER(I,J,L,IBX,5) = ga_s  / MAX( wa_s,  EXT_MIN )

             ! =============================================================
             ! IS = 6-7 : Sea Salt- only 6 is filled
             ! =============================================================
             tau_s = 0.0_f8 ;  wa_s = 0.0_f8 ;  ga_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_seasalt(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_seasalt(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_seasalt(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_seasalt(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_seasalt(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_seasalt(n,L,IB_SW)
             END DO
             RTODAER  (I,J,L,IBX,6) = tau_s * physta%pdeldry(n,L) * rga
             RTSSAER  (I,J,L,IBX,6) = wa_s  / MAX( tau_s, EXT_MIN )
             RTASYMAER(I,J,L,IBX,6) = ga_s  / MAX( wa_s,  EXT_MIN )

             ! =============================================================
             ! IS = 10-16 : Dust - only 10 is filled
             ! =============================================================
             tau_s = 0.0_f8 ;  wa_s = 0.0_f8 ;  ga_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_dust(n,L,IB_SW)
                wa_s  = wa_s  + mamoptdiag(m)%vext_dust(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_dust(n,L,IB_SW)
                ga_s  = ga_s  + mamoptdiag(m)%vext_dust(n,L,IB_SW) &
                                * mamoptdiag(m)%vssa_dust(n,L,IB_SW) &
                                * mamoptdiag(m)%vasm_dust(n,L,IB_SW)
             END DO
             RTODAER  (I,J,L,IBX,10) = tau_s * physta%pdeldry(n,L) * rga
             RTSSAER  (I,J,L,IBX,10) = wa_s  / MAX( tau_s, EXT_MIN )
             RTASYMAER(I,J,L,IBX,10) = ga_s  / MAX( wa_s,  EXT_MIN )

          END DO  ! I
          END DO  ! J
          END DO  ! L
          !$OMP END PARALLEL DO  !

       ELSE
          ! ==================================================================
          ! LW bands  ( IB = 1 .. nlwbands )
          ! In the LW, RRTMG only requires absorption optical depth.
          ! RTSSAER and RTASYMAER are zeroed; only RTODAER is filled.
          ! vext_lw_* [m2/kg_air] = abs_lw_interp * specmmr, accumulated in
          ! mam_aero_lw over modes.  The same pdeldry*rga conversion as SW
          ! gives layer AOD.  Species IS-index mapping is identical to SW.
          ! ==================================================================

          !$OMP PARALLEL DO                 &
          !$OMP DEFAULT( SHARED )           &
          !$OMP PRIVATE( I, J, L, n, m,    &
          !$OMP          tau_s )            &
          !$OMP SCHEDULE( DYNAMIC )
          DO L = 1, State_Grid%NZ
          DO J = 1, State_Grid%NY
          DO I = 1, State_Grid%NX

             ! Zero all RT tables for this LW band (SSA/g not used in LW)
             RTODAER  (I,J,L,IBX,1:State_Chm%Phot%NASPECRAD) = 0.0_f8
             RTSSAER  (I,J,L,IBX,1:State_Chm%Phot%NASPECRAD) = 0.0_f8
             RTASYMAER(I,J,L,IBX,1:State_Chm%Phot%NASPECRAD) = 0.0_f8

             ! Linear column index used by mamoptdiag (pcols ordering)
             n = J + ( I - 1 ) * State_Grid%NY

             ! =============================================================
             ! IS = 1 : Sulfate
             ! =============================================================
             tau_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_lw_sulfate(n,L,IB)
             END DO
             RTODAER(I,J,L,IBX,1) = tau_s * physta%pdeldry(n,L) * rga

#if ( ( defined MODAL_AERO_4MODE_MOM ) && ( defined MOSAIC_SPECIES ) )
             ! =============================================================
             ! IS = 2 : Nitrate  (MOSAIC_SPECIES only)
             ! =============================================================
             tau_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_lw_no3(n,L,IB)
             END DO
             RTODAER(I,J,L,IBX,2) = tau_s * physta%pdeldry(n,L) * rga

             ! =============================================================
             ! IS = 3 : Ammonium  (MOSAIC_SPECIES only)
             ! =============================================================
             tau_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_lw_nh4(n,L,IB)
             END DO
             RTODAER(I,J,L,IBX,3) = tau_s * physta%pdeldry(n,L) * rga
#endif
             ! IS = 2 and 3 remain 0.0 in the non-MOSAIC case (set above)

             ! =============================================================
             ! IS = 4 : Black Carbon
             ! =============================================================
             tau_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_lw_bc(n,L,IB)
             END DO
             RTODAER(I,J,L,IBX,4) = tau_s * physta%pdeldry(n,L) * rga

             ! =============================================================
             ! IS = 5 : Organic Aerosol  (POM + SOA + MOM if available)
             ! =============================================================
             tau_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_lw_pom(n,L,IB) &
                              + mamoptdiag(m)%vext_lw_soa(n,L,IB)
                tau_s = tau_s + mamoptdiag(m)%vext_lw_mom(n,L,IB)
             END DO
             RTODAER(I,J,L,IBX,5) = tau_s * physta%pdeldry(n,L) * rga

             ! =============================================================
             ! IS = 6-7 : Sea Salt — only 6 is filled
             ! =============================================================
             tau_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_lw_seasalt(n,L,IB)
             END DO
             RTODAER(I,J,L,IBX,6) = tau_s * physta%pdeldry(n,L) * rga

             ! =============================================================
             ! IS = 10-16 : Dust — only 10 is filled
             ! =============================================================
             tau_s = 0.0_f8
             DO m = 1, nmodes
                tau_s = tau_s + mamoptdiag(m)%vext_lw_dust(n,L,IB)
             END DO
             RTODAER(I,J,L,IBX,10) = tau_s * physta%pdeldry(n,L) * rga

          END DO  ! I
          END DO  ! J
          END DO  ! L
          !$OMP END PARALLEL DO
       END IF  ! SW / LW bands

    END DO  ! IB

    RTODAER    => NULL()
    RTSSAER    => NULL()
    RTASYMAER  => NULL()

  END SUBROUTINE MAM_OPT_to_RRTMG


  FUNCTION MamMassFrac( r_min, r_max, r_g, sigma_g ) RESULT( f )
  USE, INTRINSIC :: ISO_C_BINDING
  REAL(fp), INTENT(IN) :: r_min, r_max  ! bin edges [same units as r_g]
  REAL(fp), INTENT(IN) :: r_g           ! geometric mean radius
  REAL(fp), INTENT(IN) :: sigma_g       ! geometric standard deviation
  REAL(fp)             :: f
  REAL(fp)             :: ln_sg, cdf_max, cdf_min

  ln_sg   = LOG( sigma_g )
  cdf_min = 0.5_fp * ( 1.0_fp + ERF( LOG(r_min/r_g) / (SQRT(2.0_fp) * ln_sg) ) )
  cdf_max = 0.5_fp * ( 1.0_fp + ERF( LOG(r_max/r_g) / (SQRT(2.0_fp) * ln_sg) ) )
  f       = cdf_max - cdf_min

  END FUNCTION






!------------------------------------------------------------------------------
SUBROUTINE MAM_to_HETRATES( Input_Opt, State_Chm, State_Grid, State_Met )
!
! Replace legacy aerosol fields in State_Chm that feed KPP heterogeneous
! chemistry with MAM-derived equivalents.  Called from chemistry_mod.F90
! after RDAER and RDust_Online, under
! #if ( defined MODAL_AERO_4MODE || defined MODAL_AERO_4MODE_MOM )
! (FAB, MAM-decouple-std Step 1: was MODAL_AERO_4MODE_MOM only).
!
! FAB (MAM-decouple-std, Step 2): composition-resolved surface areas.
!   Previously all MAM wet SA went into the SUL slot and every other slot
!   (dust, BC, OC, SSA, SSC) was zeroed, which switched off halogen het chem
!   on sea salt, N2O5/HO2 uptake on dust, NO3 hydrolysis, etc.
!   Now, for each INTERSTITIAL mode m (cloud-borne mass has no particle
!   surface: it sits in droplets), the wet SA S_m (GCMAM%saer) is split among
!   the GEOS-Chem aerosol-type slots (fullchem_RateLawFuncs.F90:30-42) by the
!   component dry-volume fraction f_c,m = V_c,m / sum_c V_c,m,
!   V = mass/density (MAM specdens_amode):
!     DU1..DU7 (1-7) <- dust, Ca, CO3      (bin with R_eff closest to mode r_eff)
!     SUL      (8)   <- SO4 (non-sea-salt part), NH4, NO3
!     BKC      (9)   <- BC
!     ORC      (10)  <- POM, SOA, MOM
!     SSA      (11)  <- Na (seasalt), Cl, sea-salt SO4  in accum + Aitken
!     SSC      (12)  <- Na (seasalt), Cl, sea-salt SO4  in coarse mode
!   NOTE: in the MOSAIC build the MAM "seasalt" type (GCMAM%sslt, MAMSSLT*
!   tracers, lptr_nacl_a_amode) holds Na+ only (MAM4 naming heritage; to be
!   renamed one day).
!   Sea-salt SO4 (FAB, Step 2 amendment): MAM sea salt is emitted with its own
!   primary SO4 (HEMCO SeaSalt ext., 'MAM SSA SO4 mass fraction'), which STD
!   counts inside SALA/SALC area. The primary part of each mode's SO4 is
!   estimated from non-volatile Na and moved to the SS category:
!     SO4_ss = min( SO4, SO4_to_Na_SS * Na ),  SO4_nss = SO4 - SO4_ss (-> SUL)
!   Secondary SO4 (gas/cloud/K_MT production) stays in SUL.
!   Slots 13-14 (strat. liquid aerosol, ice) are not touched.
!   Radius of each slot = SA-weighted wet EFFECTIVE radius of contributing
!   modes, r_eff = 3V/S = r_gv,wet * exp(-0.5 ln^2 sigma) (wetrad is the
!   volume-mean geometric radius), so xVol = xArea*xRadi/3 in
!   fullchem_HetStateFuncs is the true wet volume. A slot with zero area
!   keeps its legacy radius (rate is zero anyway).
!   Mode water is apportioned among components by kappa*V (ZSR additivity,
!   kappa = MAM spechygro).
!   Fine-inorganic fields keep their STD meaning (ISORROPIA/HETP "fine"
!   system = SNA + fine sea salt):
!     aClArea/aClRadi, AeroH2O(SUL), IsorropAeroH2O(1) <- SNA + SS share of
!     accumulation + Aitken modes; IsorropAeroH2O(2) <- SNA + SS share of
!     the coarse mode.
!
! Fields overwritten:
!   AeroArea / WetAeroArea (1:NDUST+NRHAER), AeroRadi / WetAeroRadi (same,
!                             where area > 0)
!   aClArea / aClRadi       -- fine inorganic SA and r_eff (N2O5_InorgOrg,
!                              NO3 hydrolysis on SALA)
!   AeroH2O(SUL,BKC,ORC,SSA,SSC) [g/m3] -- H%xH2O (N2O5 gamma)
!   IsorropAeroH2O(1:2)     [ug/m3]     -- H%AWATER (NO3 hydrolysis on SS)
!   IsorropHplus(1)         -- accumulation-mode H+ [mol/L]
!   IsorropAeropH(1)        -- pH = -log10(H+); sets H%H_conc_Sul for
!                              HOBr/HOCl/ClNO3 het reactions
!------------------------------------------------------------------------------
    USE CMN_SIZE_Mod,    ONLY : NDUST, NRHAER
    USE Input_Opt_Mod,   ONLY : OptInput
    USE State_Chm_Mod,   ONLY : ChmState
    USE Mam_Gc_Access_Mod, ONLY : MAM_SSCpHMosaic  ! FAB TEST 2026-12-01
    USE State_Grid_Mod,  ONLY : GrdState
    USE State_Met_Mod,   ONLY : MetState
    USE precision_mod,   ONLY : fp
    USE modal_aero_data, ONLY : ntot_aspectype, specname_amode,            &
                                specdens_amode, spechygro, alnsg_amode,    &
                                modeptr_accum, modeptr_aitken, modeptr_coarse

    TYPE(OptInput), INTENT(IN)    :: Input_Opt
    TYPE(ChmState), INTENT(INOUT) :: State_Chm
    TYPE(GrdState), INTENT(IN)    :: State_Grid
    TYPE(MetState), INTENT(IN)    :: State_Met

    ! Het-chem slot indices (fullchem_RateLawFuncs.F90:30-42)
    INTEGER,  PARAMETER :: iSUL = NDUST+1, iBKC = NDUST+2, iORC = NDUST+3
    INTEGER,  PARAMETER :: iSSA = NDUST+4, iSSC = NDUST+5
    INTEGER,  PARAMETER :: NSLOT = NDUST+NRHAER
    ! Composition categories
    INTEGER,  PARAMETER :: cDST = 1, cSNA = 2, cBC = 3, cOM = 4, cSS = 5
    INTEGER,  PARAMETER :: NCAT = 5
    LOGICAL :: sscPH                ! FAB TEST 2026-12-01 (mam_ssc_ph_mosaic)
    ! GEOS-Chem dust bin effective radii [um] (fullchem_RateLawFuncs.F90:29-35)
    REAL(fp), PARAMETER :: DU_Reff_um(NDUST) = (/ 0.151_fp, 0.253_fp,       &
                           0.402_fp, 0.818_fp, 1.491_fp, 2.417_fp, 3.721_fp /)
    ! MAM species types carried in GCMAM(m)%<field>
    INTEGER,  PARAMETER :: NSPC = 12
    CHARACTER(LEN=10), PARAMETER :: spcType(NSPC) = (/                      &
         'sulfate   ', 'ammonium  ', 'nitrate   ', 'black-c   ',            &
         'p-organic ', 's-organic ', 'm-organic ', 'seasalt   ',            &
         'chloride  ', 'dust      ', 'calcium   ', 'carbonate ' /)
    INTEGER,  PARAMETER :: spcCat(NSPC) = (/ cSNA, cSNA, cSNA, cBC,         &
                           cOM, cOM, cOM, cSS, cSS, cDST, cDST, cDST /)
    ! FAB: sea-salt SO4/Na emitted mass ratio (module parameters, HEMCO values)
    REAL(fp), PARAMETER :: SO4_to_Na_SS = SS_SO4_MF / SS_NA_MF

    REAL(fp) :: rDens(NSPC), kappa(NSPC)
    REAL(fp) :: vol(NCAT), kvol(NCAT), mass(NSPC)
    REAL(fp) :: area(NSLOT), areaR(NSLOT), wat(NSLOT)
    REAL(fp) :: vtot, kvtot, S_m, reff, wm, a, w, dmin, d
    REAL(fp) :: aclA, aclAR, watFine, watCoarse
    INTEGER  :: I, J, L, m, k, t, c, iDU, nmodes
    LOGICAL  :: isFine
    LOGICAL  :: lstratBox        ! FAB (register #19): box is above the tropopause

    nmodes = SIZE( State_Chm%GCMAM )

    ! Inverse density [m3/kg] and kappa of each carried species type, taken
    ! from MAM (rad_cnst physprop); types absent from this build get 0.
    rDens = 0.0_fp
    kappa = 0.0_fp
    DO k = 1, NSPC
       DO t = 1, ntot_aspectype
          IF ( TRIM(specname_amode(t)) == TRIM(spcType(k)) ) THEN
             IF ( specdens_amode(t) > 0.0_fp .AND.                          &
                  specdens_amode(t) < 1.0e+20_fp ) THEN
                rDens(k) = 1.0_fp / specdens_amode(t)
                kappa(k) = MAX( spechygro(t), 0.0_fp )
             ENDIF
             EXIT
          ENDIF
       END DO
    END DO

    !$OMP PARALLEL DO                                                        &
    !$OMP DEFAULT( SHARED )                                                  &
    !$OMP PRIVATE( I, J, L, m, k, c, iDU, isFine, vol, kvol, mass, area )    &
    !$OMP PRIVATE( areaR, wat, vtot, kvtot, S_m, reff, wm, a, w, dmin, d )   &
    !$OMP PRIVATE( aclA, aclAR, watFine, watCoarse, lstratBox )              &
    !$OMP COLLAPSE( 3 )                                                      &
    !$OMP SCHEDULE( DYNAMIC )
    DO L = 1, State_Grid%NZ
    DO J = 1, State_Grid%NY
    DO I = 1, State_Grid%NX

       area      = 0.0_fp
       areaR     = 0.0_fp
       wat       = 0.0_fp
       aclA      = 0.0_fp
       aclAR     = 0.0_fp
       watFine   = 0.0_fp
       watCoarse = 0.0_fp

       ! FAB (MAM-decouple-std, register #19): above the tropopause the
       ! sulfate-nitrate-ammonium system belongs to UCX -- stratospheric
       ! aerosol enters KPP through slot 13 (SLA) and slot 14 (PSC) only.
       ! STD enforces this in RDAER, which sets SO4_NH4_NIT/SO4/NH4/NIT/HMS
       ! to zero in stratospheric boxes and fills SLA/SPA instead
       ! (aerosol_mod.F90:449-459), leaving the dust, BC, OC and sea-salt
       ! slots populated. Mirror it exactly by dropping the SNA category
       ! here, so MAM SNA is no longer added *on top of* the UCX SLA term in
       ! N2O5uptkByH2O and in the stratBox branches of HOBr/HOCl/ClNO3 + HCl
       ! /HBr, and so the unguarded SUL-slot uses (HO2uptk1stOrd,
       ! BrNO3uptkByH2O, IONO2uptkByH2O, NO2uptk1stOrdAndCloud) go back to
       ! zero aloft as in STD (devnotes 11.14.2).
       !   Gate: InStratMeso = .not. InTroposphere (calc_met_mod.F90:573-578),
       !   the same boxes as the MOSAIC gate in MAM_DRIV (register #18).
       !   Dust/BC/OC/sea salt are deliberately NOT masked -- STD does not
       !   mask them either, and any genuine UTLS dust or BC near the
       !   tropopause is real het-chem surface.
       !   pH: IsorropHplus/IsorropAeropH are still set at all levels below.
       !   With area(iSUL) = 0 aloft the acid-dependent rates are zero
       !   regardless, so this is moot here; the pH-when-dry question is
       !   register #11.
       lstratBox = State_Met%InStratMeso(I,J,L)

       DO m = 1, nmodes

          State_Chm%GCMAM(m)%fss(I,J,L) = 0.0_fp

          S_m = State_Chm%GCMAM(m)%saer(I,J,L)          ! [cm2/cm3]
          IF ( S_m <= 0.0_fp ) CYCLE

          ! Interstitial component masses [kg/m3] (allocated only if carried)
          mass = 0.0_fp
          IF ( State_Chm%GCMAM(m)%lso4  ) mass(1)  = State_Chm%GCMAM(m)%so4 (I,J,L)
          IF ( State_Chm%GCMAM(m)%lnh4  ) mass(2)  = State_Chm%GCMAM(m)%nh4 (I,J,L)
          IF ( State_Chm%GCMAM(m)%lno3  ) mass(3)  = State_Chm%GCMAM(m)%no3 (I,J,L)
          IF ( State_Chm%GCMAM(m)%lbc   ) mass(4)  = State_Chm%GCMAM(m)%bc  (I,J,L)
          IF ( State_Chm%GCMAM(m)%lpom  ) mass(5)  = State_Chm%GCMAM(m)%pom (I,J,L)
          IF ( State_Chm%GCMAM(m)%lsoa  ) mass(6)  = State_Chm%GCMAM(m)%soa (I,J,L)
          IF ( State_Chm%GCMAM(m)%lmom  ) mass(7)  = State_Chm%GCMAM(m)%mom (I,J,L)
          IF ( State_Chm%GCMAM(m)%lsslt ) mass(8)  = State_Chm%GCMAM(m)%sslt(I,J,L)
          IF ( State_Chm%GCMAM(m)%lcl   ) mass(9)  = State_Chm%GCMAM(m)%cl  (I,J,L)
          IF ( State_Chm%GCMAM(m)%ldust ) mass(10) = State_Chm%GCMAM(m)%dust(I,J,L)
          IF ( State_Chm%GCMAM(m)%lca   ) mass(11) = State_Chm%GCMAM(m)%ca  (I,J,L)
          IF ( State_Chm%GCMAM(m)%lco3  ) mass(12) = State_Chm%GCMAM(m)%co3 (I,J,L)

          ! Dry volume and kappa*volume per category
          vol  = 0.0_fp
          kvol = 0.0_fp
          DO k = 1, NSPC
             c       = spcCat(k)
             a       = MAX( mass(k), 0.0_fp ) * rDens(k)
             vol(c)  = vol(c)  + a
             kvol(c) = kvol(c) + kappa(k) * a
          END DO

          ! FAB: move primary sea-salt SO4 (estimated from Na = mass(8)) from
          ! the SNA to the SS category (see header)
          a = MIN( MAX( mass(1), 0.0_fp ),                                   &
                   SO4_to_Na_SS * MAX( mass(8), 0.0_fp ) ) * rDens(1)
          a = MIN( a, vol(cSNA) )
          vol(cSNA)  = vol(cSNA)  - a
          vol(cSS)   = vol(cSS)   + a
          kvol(cSNA) = MAX( kvol(cSNA) - kappa(1) * a, 0.0_fp )
          kvol(cSS)  = kvol(cSS)  + kappa(1) * a

          vtot  = SUM( vol  )
          kvtot = SUM( kvol )
          IF ( vtot <= 0.0_fp ) CYCLE

          ! FAB (devnotes 11.25.17): sea-salt share of the mode dry volume, the
          ! same fraction that sizes the SSA/SSC slot below. Used to put only
          ! the sea-salt share of coarse NO3- in the N2O5 nitrate molarity,
          ! so numerator and volume describe the same population.
          State_Chm%GCMAM(m)%fss(I,J,L) = vol(cSS) / vtot

          ! Wet effective radius [cm]: wetrad [m] is volume-mean geometric
          reff = State_Chm%GCMAM(m)%wetrad(I,J,L)                           &
               * EXP( -0.5_fp * alnsg_amode(m)**2 ) * 1.0e+2_fp

          ! Mode aerosol water [kg/m3]: aerwat [kg/kg] * AIRDEN [kg/m3]
          wm = MAX( State_Chm%GCMAM(m)%aerwat(I,J,L), 0.0_fp )              &
             * State_Met%AIRDEN(I,J,L)

          isFine = ( m == modeptr_accum .OR. m == modeptr_aitken )

          ! Dust bin whose effective radius is closest (log space)
          iDU  = 1
          dmin = HUGE( 1.0_fp )
          DO k = 1, NDUST
             d = ABS( LOG( MAX( reff, 1.0e-10_fp ) * 1.0e+4_fp / DU_Reff_um(k) ) )
             IF ( d < dmin ) THEN
                dmin = d
                iDU  = k
             ENDIF
          END DO

          DO c = 1, NCAT
             IF ( vol(c) <= 0.0_fp ) CYCLE
             ! FAB (register #19): SNA belongs to UCX above the tropopause.
             ! Skipping here removes it from the SUL slot AND from the
             ! fine/coarse inorganic accumulators (aClArea, IsorropAeroH2O),
             ! which is what RDAER's SO4_NH4_NIT = 0 does in STD.
             IF ( lstratBox .AND. c == cSNA ) CYCLE
             a = S_m * vol(c) / vtot
             IF ( kvtot > 0.0_fp ) THEN
                w = wm * kvol(c) / kvtot
             ELSE
                w = wm * vol(c) / vtot
             ENDIF
             SELECT CASE ( c )
                CASE ( cDST )
                   k = iDU
                CASE ( cSNA )
                   k = iSUL
                CASE ( cBC )
                   k = iBKC
                CASE ( cOM )
                   k = iORC
                CASE ( cSS )
                   k = iSSA
                   IF ( m == modeptr_coarse ) k = iSSC
             END SELECT
             area(k)  = area(k)  + a
             areaR(k) = areaR(k) + a * reff
             wat(k)   = wat(k)   + w

             ! Fine / coarse inorganic system (STD ISORROPIA meaning)
             IF ( c == cSNA .OR. c == cSS ) THEN
                IF ( isFine ) THEN
                   aclA    = aclA    + a
                   aclAR   = aclAR   + a * reff
                   watFine = watFine + w
                ELSE IF ( m == modeptr_coarse ) THEN
                   watCoarse = watCoarse + w
                ENDIF
             ENDIF
          END DO

       END DO   ! modes

       ! Surface areas [cm2/cm3] and effective radii [cm]
       State_Chm%AeroArea   (I,J,L,1:NSLOT) = area
       State_Chm%WetAeroArea(I,J,L,1:NSLOT) = area
       DO k = 1, NSLOT
          IF ( area(k) > 0.0_fp ) THEN
             State_Chm%AeroRadi   (I,J,L,k) = areaR(k) / area(k)
             State_Chm%WetAeroRadi(I,J,L,k) = areaR(k) / area(k)
          ENDIF
       END DO

       ! Aerosol water per slot [g/m3] (dust slots are not set in STD either)
       State_Chm%AeroH2O(I,J,L,iSUL) = watFine    * 1.0e+3_fp
       State_Chm%AeroH2O(I,J,L,iBKC) = wat(iBKC)  * 1.0e+3_fp
       State_Chm%AeroH2O(I,J,L,iORC) = wat(iORC)  * 1.0e+3_fp
       State_Chm%AeroH2O(I,J,L,iSSA) = wat(iSSA)  * 1.0e+3_fp
       State_Chm%AeroH2O(I,J,L,iSSC) = wat(iSSC)  * 1.0e+3_fp

       ! Fine inorganic SA [cm2/cm3] and r_eff [cm]
       State_Chm%aClArea(I,J,L) = aclA
       IF ( aclA > 0.0_fp ) State_Chm%aClRadi(I,J,L) = aclAR / aclA

       ! Inorganic aerosol water, fine / coarse [ug/m3] (H%AWATER)
       State_Chm%IsorropAeroH2O(I,J,L,1) = watFine   * 1.0e+9_fp
       State_Chm%IsorropAeroH2O(I,J,L,2) = watCoarse * 1.0e+9_fp

    END DO
    END DO
    END DO
    !$OMP END PARALLEL DO

    ! -----------------------------------------------------------------------
    ! IsorropHplus / IsorropAeropH: aerosol H+ and pH from MAM accumulation
    ! mode, replacing the ISORROPIA values (zero when bypassed).
    ! IsorropHplus(1) [mol/L] -> H%H_plus in fullchem_HetStateFuncs.
    ! IsorropAeropH(1) = -log10(H+) -> H%pHSSA(1) -> H%H_conc_Sul used by
    ! HOBr/HOCl/ClNO3 heterogeneous reactions.
    ! -----------------------------------------------------------------------
    sscPH = MAM_SSCpHMosaic()
    !$OMP PARALLEL DO          &
    !$OMP DEFAULT( SHARED )    &
    !$OMP PRIVATE( I, J, L )  &
    !$OMP SCHEDULE( DYNAMIC )
    DO I = 1, State_Grid%NX
    DO J = 1, State_Grid%NY
    DO L = 1, State_Grid%NZ
       State_Chm%IsorropHplus(I,J,L,1)  = State_Chm%GCMAM(1)%hplus(I,J,L)
       State_Chm%IsorropAeropH(I,J,L,1) =                            &
            -LOG10( MAX( State_Chm%GCMAM(1)%hplus(I,J,L), 1.0e-30_fp ) )
       ! FAB TEST (2026-12-01): coarse slot from MOSAIC mode 3 (coarse),
       ! only with &ssalk_input mam_ssc_ph_mosaic = 1 (sscPH). Read by KPP as
       ! H%H_conc_SSC (HOBr/HOCl on SSC) and H%phSSA(2) (ClNO2 + BrSALC
       ! branching, Cl path on if pH < 2). hplus = 0 = no valid MOSAIC H+
       ! (no aerosol water) -> STD pH 5. Switch off: slot 2 left as before
       ! (never filled under MAM, = 0 from init -> ClNO2 Cl path always on;
       ! pre-existing, see devnotes / register #10).
       IF ( sscPH ) THEN
          State_Chm%IsorropHplus(I,J,L,2) = State_Chm%GCMAM(3)%hplus(I,J,L)
          IF ( State_Chm%GCMAM(3)%hplus(I,J,L) > 0.0_fp ) THEN
             State_Chm%IsorropAeropH(I,J,L,2) =                      &
                  -LOG10( State_Chm%GCMAM(3)%hplus(I,J,L) )
          ELSE
             State_Chm%IsorropAeropH(I,J,L,2) = 5.0_fp
          ENDIF
       ENDIF
    END DO
    END DO
    END DO
    !$OMP END PARALLEL DO

END SUBROUTINE MAM_to_HETRATES

!------------------------------------------------------------------------------
SUBROUTINE MAM_OPT_to_PHOTOL( Input_Opt, State_Chm, State_Grid, State_Met )
!
! Replace ODAER and ODMDUST at 1000 nm (Fast-JX photolysis reference
! wavelength) with MAM optical depths from mamoptdiag.
!
! RDAER fills ODAER slots 1:NRHAER from legacy species masses; RDUST_ONLINE
! fills ODMDUST(1:NDUST) from standard dust bins.  This routine zeroes both
! sets and fills ODAER slot 1 with the total MAM extinction optical depth
! (tauxar summed over all modes).  tauxar already integrates every species in
! each mode (sulfate, BC, OC, sea salt, dust, ...) so no explicit species
! mapping is needed and coarse-mode dust is automatically included, avoiding
! double-counting with ODMDUST.  RDUST_ONLINE still runs for its surface-area
! and heterogeneous-chemistry outputs; only its optical depth is suppressed.
!
! Slot 1 retains the SNA Mie entry for Fast-JX UV spectral scaling — a
! reasonable bulk aerosol proxy.  Strat aerosol slots (NRHAER+1:NAER) are
! left untouched; they are filled afterwards by the strat aerosol loop.
!
! FAB (MAM-decouple-std, register #20): the MAM optical depth is accumulated
! in TROPOSPHERIC boxes only.  Above the tropopause the strat aerosol loop
! that runs immediately after this call (aerosol_mod.F90, "Account for
! stratospheric aerosols") fills the UCX SLA/PSC slots; adding MAM's own OD
! at those levels counted stratospheric aerosol twice in Fast-JX
! (devnotes 11.14.2).  Slot 1 was already zeroed for the whole column above,
! so skipping the accumulation leaves it at zero aloft — MAM is optically
! invisible there and UCX is the sole owner, mirroring RDAER/#19 for the
! het-chem surfaces.
!
! Precision note: the legacy code looks up Mie coefficients at exactly 1000 nm
! (one of the 11 discrete wavelengths in the GC aerosol optics dat files).
! MAM tauxar is a band-average over SW band 8 (8050-12850 cm-1, 778-1242 nm),
! a broader spectral range.  This is inherent to the MAM optics data structure
! which is discretised to RRTMG-SW bands, not individual wavelengths.
!------------------------------------------------------------------------------
    USE CMN_SIZE_Mod,   ONLY : NRHAER, NDUST
    USE Input_Opt_Mod,  ONLY : OptInput
    USE State_Chm_Mod,  ONLY : ChmState
    USE State_Grid_Mod, ONLY : GrdState
    USE State_Met_Mod,  ONLY : MetState
    USE mam_opt,        ONLY : mamoptdiag
    USE precision_mod,  ONLY : f8

    TYPE(OptInput), INTENT(IN)    :: Input_Opt
    TYPE(ChmState), INTENT(INOUT) :: State_Chm
    TYPE(GrdState), INTENT(IN)    :: State_Grid
    TYPE(MetState), INTENT(IN)    :: State_Met   ! FAB (#20): tropopause gate

    ! Band 8 of the 14 SW bands in the MAM optics data files (8050-12850 cm-1,
    ! 778-1242 nm).  Fixed by the optics file format; independent of whether
    ! RRTMG radiation is active at runtime.
    INTEGER, PARAMETER :: IB_1000 = 8

    REAL(f8), POINTER :: ODAER  (:,:,:,:,:)
    REAL(f8), POINTER :: ODMDUST(:,:,:,:,:)
    INTEGER           :: I, J, L, m, n, nmodes, IWV1000

    ODAER   => State_Chm%Phot%ODAER
    ODMDUST => State_Chm%Phot%ODMDUST
    IWV1000  = State_Chm%Phot%IWV1000
    nmodes   = SIZE( mamoptdiag )

    ! Zero legacy hygroscopic and dust optical depths at the 1000-nm index
    ODAER  (:,:,:,IWV1000,1:NRHAER) = 0.0_f8
    ODMDUST(:,:,:,IWV1000,1:NDUST)  = 0.0_f8

    ! Accumulate total MAM optical depth (all modes) into slot 1
    DO m = 1, nmodes
       !$OMP PARALLEL DO                &
       !$OMP DEFAULT( SHARED )          &
       !$OMP PRIVATE( I, J, L, n )     &
       !$OMP SCHEDULE( DYNAMIC )
       DO I = 1, State_Grid%NX
       DO J = 1, State_Grid%NY
          n = J + ( I - 1 ) * State_Grid%NY
          DO L = 1, State_Grid%NZ
             ! FAB (register #20): troposphere only -- UCX owns the
             ! stratospheric slots, filled by the strat loop after this call
             IF ( State_Met%InStratMeso(I,J,L) ) CYCLE
             ODAER(I,J,L,IWV1000,1) = ODAER(I,J,L,IWV1000,1) &
                                     + mamoptdiag(m)%tauxar(n,L,IB_1000)
          END DO
       END DO
       END DO
       !$OMP END PARALLEL DO
    END DO

    ODAER   => NULL()
    ODMDUST => NULL()

END SUBROUTINE MAM_OPT_to_PHOTOL

  END MODULE MAM_DRIV_MOD
!FAB#endif
