MODULE ModMCFMWrapper
implicit none
private

public :: MCFM_firsttime
public :: Setup_MCFM_qqVVqq_firsttime,Setup_MCFM_gg4f_firsttime,Setup_MCFM_qqVVqq,Setup_MCFM_gg4f,Check_APartHash_MCFM_qqVVqq,EvalAmp_qqVVqq,EvalAmp_gg4f

integer, parameter, public :: mxpart=14
integer, parameter :: mxdim=26
integer, parameter :: nf=5
character*30 :: MCFM_runstring

integer, parameter :: &
   gHIGGS_KAPPA=1, &
   gHIGGS_KAPPA_TILDE=2, &
   SIZE_HQQ=2
integer, parameter :: &
   gHIGGS_GG_2=1, &
   gHIGGS_GG_3=2, &
   gHIGGS_GG_4=3, &
   SIZE_HGG=3
integer, parameter :: &
   gHIGGS_VV_1=1, &
   gHIGGS_VV_2=2, &
   gHIGGS_VV_3=3, &
   gHIGGS_VV_4=4, &
   gHIGGS_ZA_2=5, &
   gHIGGS_ZA_3=6, &
   gHIGGS_ZA_4=7, &
   gHIGGS_AA_2=8, &
   gHIGGS_AA_3=9, &
   gHIGGS_AA_4=10, &
   gHIGGS_VV_1_PRIME=11, &
   gHIGGS_VV_1_PRIME2=12, &
   gHIGGS_VV_1_PRIME3=13, &
   gHIGGS_VV_1_PRIME4=14, &
   gHIGGS_VV_1_PRIME5=15, &
   gHIGGS_VV_2_PRIME=16, &
   gHIGGS_VV_2_PRIME2=17, &
   gHIGGS_VV_2_PRIME3=18, &
   gHIGGS_VV_2_PRIME4=19, &
   gHIGGS_VV_2_PRIME5=20, &
   gHIGGS_VV_3_PRIME=21, &
   gHIGGS_VV_3_PRIME2=22, &
   gHIGGS_VV_3_PRIME3=23, &
   gHIGGS_VV_3_PRIME4=24, &
   gHIGGS_VV_3_PRIME5=25, &
   gHIGGS_VV_4_PRIME=26, &
   gHIGGS_VV_4_PRIME2=27, &
   gHIGGS_VV_4_PRIME3=28, &
   gHIGGS_VV_4_PRIME4=29, &
   gHIGGS_VV_4_PRIME5=30, &
   gHIGGS_ZA_1_PRIME2=31, &
   gHIGGS_VV_1_PRIME6=32, &
   gHIGGS_VV_1_PRIME7=33, &
   gHIGGS_VV_2_PRIME6=34, &
   gHIGGS_VV_2_PRIME7=35, &
   gHIGGS_VV_3_PRIME6=36, &
   gHIGGS_VV_3_PRIME7=37, &
   gHIGGS_VV_4_PRIME6=38, &
   gHIGGS_VV_4_PRIME7=39, &
   SIZE_HVV=39
integer, parameter :: &
   LambdaHIGGS_QSQ_VV_1=1, &
   LambdaHIGGS_QSQ_VV_2=2, &
   LambdaHIGGS_QSQ_VV_3=3, &
   LambdaHIGGS_QSQ_VV_4=4, &
   SIZE_HVV_LAMBDAQSQ=4
integer, parameter :: &
   cLambdaHIGGS_VV_QSQ1=1, &
   cLambdaHIGGS_VV_QSQ2=2, &
   cLambdaHIGGS_VV_QSQ12=3, &
   SIZE_HVV_CQSQ=3
integer, parameter :: &
   gZPRIME_QQ_LEFT=1, &
   gZPRIME_QQ_RIGHT=2, &
   SIZE_ZQQ=2
integer, parameter :: &
   gZPRIME_VV_1=1, &
   gZPRIME_VV_2=2, &
   SIZE_ZVV=2
integer, parameter :: &
   gGRAVITON_QQ_LEFT=1, &
   gGRAVITON_QQ_RIGHT=2, &
   SIZE_GQQ=2
integer, parameter :: &
   gGRAVITON_GG_1=1, &
   gGRAVITON_GG_2=2, &
   gGRAVITON_GG_3=3, &
   gGRAVITON_GG_4=4, &
   gGRAVITON_GG_5=5, &
   SIZE_GGG=5
integer, parameter :: &
   gGRAVITON_VV_1=1, &
   gGRAVITON_VV_2=2, &
   gGRAVITON_VV_3=3, &
   gGRAVITON_VV_4=4, &
   gGRAVITON_VV_5=5, &
   gGRAVITON_VV_6=6, &
   gGRAVITON_VV_7=7, &
   gGRAVITON_VV_8=8, &
   gGRAVITON_VV_9=9, &
   gGRAVITON_VV_10=10, &
   SIZE_GVV=10
integer, parameter :: &
   gATQGC_dVA=1, &
   gATQGC_dPA=2, &
   gATQGC_dMA=3, &
   gATQGC_dFourA=4, &
   gATQGC_dVZ=5, &
   gATQGC_dPZ=6, &
   gATQGC_dMZ=7, &
   gATQGC_dFourZ=8, &
   gATQGC_dAAWpWm=9, &
   gATQGC_dZAWpWm=10, &
   gATQGC_dZZWpWm=11, &
   gAlpha_SMEW=12, &
   gCW=13, &
   SIZE_ATQGC=13


contains


subroutine MCFM_firsttime()
   ! This function should NEVER use anything from ModParameters
   ! It should just transfer parameters
   implicit none
   ! Cannot just pass these as arguments. Need to specify the char lengths
   ! Otherwise MCFM crashes.
   character*72 :: inputfile,workdir

   ! For Init_MCFMCommon_energy
   double precision sqrts

   ! For Init_MCFMCommon_masses
   double precision &
      md_in, mu_in, ms_in, mc_in, mb_in, mt_in, &
      mel_in, mmu_in, mtau_in, &
      hmass_in, hwidth_in, &
      h2mass_in, h2width_in, &
      wmass_in, wwidth_in, &
      zmass_in, zwidth_in, &
      twidth_in, &
      tauwidth_in

   ! For Init_MCFMCommon_ewinput
   double precision Gf_inp_in,aemmz_inp_in,xw_inp_in,wmass_inp_in,zmass_inp_in

   ! For Init_MCFMCommon_spinzerohiggs_anomcoupl
   double complex Hggcoupl(1:SIZE_HGG)
   double complex Httcoupl(1:SIZE_HQQ)
   double complex Hbbcoupl(1:SIZE_HQQ)
   double complex Hg4g4coupl(1:SIZE_HGG)
   double complex Ht4t4coupl(1:SIZE_HQQ)
   double complex Hb4b4coupl(1:SIZE_HQQ)

   double complex Hzzcoupl(1:SIZE_HVV)
   double complex Hwwcoupl(1:SIZE_HVV)

   double precision Hb4b4_mb_4gen
   double precision Ht4t4_mt_4gen

   double precision HLambdaBSM
   double precision HLambda_Q
   double precision HLambda_zgs1
   double precision HzzLambda(1:SIZE_HVV_LAMBDAQSQ)
   double precision HwwLambda(1:SIZE_HVV_LAMBDAQSQ)

   double precision HzzLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)
   double precision HwwLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)

   integer HzzCLambda_qsq(1:SIZE_HVV_CQSQ)
   integer HwwCLambda_qsq(1:SIZE_HVV_CQSQ)

   integer separateWWZZcouplings

   ! Second resonance couplings
   double complex H2ggcoupl(1:SIZE_HGG)
   double complex H2ttcoupl(1:SIZE_HQQ)
   double complex H2bbcoupl(1:SIZE_HQQ)
   double complex H2g4g4coupl(1:SIZE_HGG)
   double complex H2t4t4coupl(1:SIZE_HQQ)
   double complex H2b4b4coupl(1:SIZE_HQQ)

   double complex H2zzcoupl(1:SIZE_HVV)
   double complex H2wwcoupl(1:SIZE_HVV)

   double precision H2LambdaBSM
   double precision H2Lambda_Q
   double precision H2Lambda_zgs1
   double precision H2zzLambda(1:SIZE_HVV_LAMBDAQSQ)
   double precision H2wwLambda(1:SIZE_HVV_LAMBDAQSQ)

   double precision H2zzLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)
   double precision H2wwLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)

   integer H2zzCLambda_qsq(1:SIZE_HVV_CQSQ)
   integer H2wwCLambda_qsq(1:SIZE_HVV_CQSQ)

   ! EW continuum couplings
   double complex aTQGCcoupl(1:SIZE_ATQGC)


   inputfile='input.DAT'
   workdir='./'

   call mcfm_init(inputfile,workdir)

   ! For Init_MCFMCommon_energy
   call GetColliderEnergy(sqrts)
   call Init_MCFMCommon_energy(sqrts)

   ! For Init_MCFMCommon_masses
   call GetMassesWidths( &
      md_in, mu_in, ms_in, mc_in, mb_in, mt_in, &
      mel_in, mmu_in, mtau_in, &
      hmass_in, hwidth_in, &
      h2mass_in, h2width_in, &
      wmass_in, wwidth_in, &
      zmass_in, zwidth_in, &
      twidth_in, &
      tauwidth_in &
      )

   call Init_MCFMCommon_masses( &
      md_in, mu_in, ms_in, mc_in, mb_in, mt_in, &
      mel_in, mmu_in, mtau_in, &
      hmass_in, hwidth_in, &
      wmass_in, wwidth_in, &
      zmass_in, zwidth_in, &
      twidth_in, &
      tauwidth_in &
      )

   ! EW parameters
   call Init_MCFMCommon_ewscheme()
   call GetEWInputs(Gf_inp_in,aemmz_inp_in,xw_inp_in,wmass_inp_in,zmass_inp_in)
   call Init_MCFMCommon_ewinput(Gf_inp_in,aemmz_inp_in,xw_inp_in,wmass_inp_in,zmass_inp_in)
   call coupling() ! Let MCFM calculate couplings from ewinput as it likes

   call couplzajk()

   ! For Init_MCFMCommon_spinzerohiggs_anomcoupl
   call GetGen4QuarkMasses(Hb4b4_mb_4gen,Ht4t4_mt_4gen)
   call GetLambdaBSM(HLambdaBSM,H2LambdaBSM)
   call GetDistinguishWWCouplingsFlag(separateWWZZcouplings)

!  first resonance
   call GetSpinZeroGGCouplings(1, Hggcoupl, Hg4g4coupl)
   call GetSpinZeroQQCouplings(1, 6, Httcoupl, Ht4t4coupl)
   call GetSpinZeroQQCouplings(1, 5, Hbbcoupl, Hb4b4coupl)
   call GetSpinZeroVVCouplings(1, .false., Hzzcoupl, HzzCLambda_qsq, HzzLambda_qsq, HzzLambda, HLambda_zgs1, HLambda_Q)
   call GetSpinZeroVVCouplings(1, .true., Hwwcoupl, HwwCLambda_qsq, HwwLambda_qsq, HwwLambda, HLambda_zgs1, HLambda_Q)

!  second resonance
   call GetSpinZeroGGCouplings(2, H2ggcoupl, H2g4g4coupl)
   call GetSpinZeroQQCouplings(2, 6, H2ttcoupl, H2t4t4coupl)
   call GetSpinZeroQQCouplings(2, 5, H2bbcoupl, H2b4b4coupl)
   call GetSpinZeroVVCouplings(2, .false., H2zzcoupl, H2zzCLambda_qsq, H2zzLambda_qsq, H2zzLambda, H2Lambda_zgs1, H2Lambda_Q)
   call GetSpinZeroVVCouplings(2, .true.,  H2wwcoupl, H2wwCLambda_qsq, H2wwLambda_qsq, H2wwLambda, H2Lambda_zgs1, H2Lambda_Q)

!  aTQGC
   call GetATQGCCouplings(aTQGCcoupl)


   call Init_MCFMCommon_ql()

   call Init_MCFMCommon_spinzerohiggs_anomcoupl( &
                                                Hggcoupl,Httcoupl,Hbbcoupl,          &
                                                Hg4g4coupl,Ht4t4coupl,Hb4b4coupl,    &
                                                Hzzcoupl,Hwwcoupl,     &
                                                Hb4b4_mb_4gen,Ht4t4_mt_4gen, &
                                                HLambdaBSM,HLambda_Q,HLambda_zgs1,HzzLambda,HwwLambda, &
                                                HzzLambda_qsq,HwwLambda_qsq,HzzCLambda_qsq,HwwCLambda_qsq,   &
                                                separateWWZZcouplings,  &
                                                h2mass_in, h2width_in, &
                                                H2ggcoupl,H2ttcoupl,H2bbcoupl,          &
                                                H2g4g4coupl,H2t4t4coupl,H2b4b4coupl,    &
                                                H2zzcoupl,H2wwcoupl,   &
                                                H2LambdaBSM,H2Lambda_Q,H2Lambda_zgs1,H2zzLambda,H2wwLambda, &
                                                H2zzLambda_qsq,H2wwLambda_qsq,H2zzCLambda_qsq,H2wwCLambda_qsq, &
                                                aTQGCcoupl &
                                               )


end subroutine






! replace variables defined through input.DAT
! equivalent to the following MELA functions
! - TEvtProb::InitializeMCFM
! - TEvtProb::CrossInitialize
! - TUtil::SetEwkCouplingParameters
! - TUtil::SetMass
! - TUtil::SetDecayWidth
! - TUtil::SetCKMElements
! - TUtil::SetMCFMSpinZeroCouplings
! For each common block, have one function
! to re-group MELA calls into the different common blocks.
! Somehow re-defining the common blocks is allowed, not sure why/how.

subroutine Init_MCFMCommon_energy(collider_energy)
   implicit none
   real(8), intent(in) :: collider_energy
   ! MCFM declarations
   double precision sqrts
   common/energy/sqrts
   sqrts = dble(collider_energy)
end subroutine

subroutine Init_MCFMCommon_masses( &
   md_in, mu_in, ms_in, mc_in, mb_in, mt_in, &
   mel_in, mmu_in, mtau_in, &
   hmass_in, hwidth_in, &
   wmass_in, wwidth_in, &
   zmass_in, zwidth_in, &
   twidth_in, &
   tauwidth_in &
   )
   implicit none
   double precision &
   md_in, mu_in, ms_in, mc_in, mb_in, mt_in, &
   mel_in, mmu_in, mtau_in, &
   hmass_in, hwidth_in, &
   wmass_in, wwidth_in, &
   zmass_in, zwidth_in, &
   twidth_in, &
   tauwidth_in
   ! MCFM declarations
   double precision &
   md, mu, ms, mc, mb, mt, &
   mel, mmu, mtau, &
   hmass, hwidth, &
   wmass, wwidth, &
   zmass, zwidth, &
   twidth, &
   tauwidth, &
   mtausq, mcsq, mbsq
   common/masses/ &
   md, mu, ms, mc, mb, mt, &
   mel, mmu, mtau, &
   hmass, hwidth, &
   wmass, wwidth, &
   zmass, zwidth, &
   twidth, &
   tauwidth, &
   mtausq, mcsq, mbsq

   md = md_in
   mu = mu_in
   ms = ms_in

   mc = mc_in
   mcsq = mc**2

   mb = mb_in
   mbsq = mb**2

   mt = mt_in
   twidth = twidth_in

   mel = mel_in
   mmu = mmu_in

   mtau = mtau_in
   tauwidth = tauwidth_in
   mtausq = mtau**2

   hmass = hmass_in
   hwidth = hwidth_in

   wmass = wmass_in
   wwidth = wwidth_in
   zmass = zmass_in
   zwidth = zwidth_in
end subroutine

subroutine Init_MCFMCommon_spinzerohiggs_anomcoupl( &
   Hggcoupl,Httcoupl,Hbbcoupl,          &
   Hg4g4coupl,Ht4t4coupl,Hb4b4coupl,    &
   Hzzcoupl,Hwwcoupl,     &
   Hb4b4_mb_4gen,Ht4t4_mt_4gen, &
   HLambdaBSM,HLambda_Q,HLambda_zgs1,HzzLambda,HwwLambda, &
   HzzLambda_qsq,HwwLambda_qsq,HzzCLambda_qsq,HwwCLambda_qsq,   &
   separateWWZZcouplings,  &
   h2mass_in, h2width_in, &
   H2ggcoupl,H2ttcoupl,H2bbcoupl,          &
   H2g4g4coupl,H2t4t4coupl,H2b4b4coupl,    &
   H2zzcoupl,H2wwcoupl,   &
   H2LambdaBSM,H2Lambda_Q,H2Lambda_zgs1,H2zzLambda,H2wwLambda, &
   H2zzLambda_qsq,H2wwLambda_qsq,H2zzCLambda_qsq,H2wwCLambda_qsq, &
   aTQGCcoupl &
   )
   implicit none
   double complex Hggcoupl(1:SIZE_HGG)
   double complex Httcoupl(1:SIZE_HQQ)
   double complex Hbbcoupl(1:SIZE_HQQ)
   double complex Hg4g4coupl(1:SIZE_HGG)
   double complex Ht4t4coupl(1:SIZE_HQQ)
   double complex Hb4b4coupl(1:SIZE_HQQ)

   double complex Hzzcoupl(1:SIZE_HVV)
   double complex Hwwcoupl(1:SIZE_HVV)

   double precision Hb4b4_mb_4gen
   double precision Ht4t4_mt_4gen

   double precision HLambdaBSM
   double precision HLambda_Q
   double precision HLambda_zgs1
   double precision HzzLambda(1:SIZE_HVV_LAMBDAQSQ)
   double precision HwwLambda(1:SIZE_HVV_LAMBDAQSQ)

   double precision HzzLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)
   double precision HwwLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)

   integer HzzCLambda_qsq(1:SIZE_HVV_CQSQ)
   integer HwwCLambda_qsq(1:SIZE_HVV_CQSQ)

   integer separateWWZZcouplings

   double precision h2mass_in, h2width_in

   ! Secomd resonance couplings
   double complex H2ggcoupl(1:SIZE_HGG)
   double complex H2ttcoupl(1:SIZE_HQQ)
   double complex H2bbcoupl(1:SIZE_HQQ)
   double complex H2g4g4coupl(1:SIZE_HGG)
   double complex H2t4t4coupl(1:SIZE_HQQ)
   double complex H2b4b4coupl(1:SIZE_HQQ)

   double complex H2zzcoupl(1:SIZE_HVV)
   double complex H2wwcoupl(1:SIZE_HVV)

   double precision H2LambdaBSM
   double precision H2Lambda_Q
   double precision H2Lambda_zgs1
   double precision H2zzLambda(1:SIZE_HVV_LAMBDAQSQ)
   double precision H2wwLambda(1:SIZE_HVV_LAMBDAQSQ)

   double precision H2zzLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)
   double precision H2wwLambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)

   integer H2zzCLambda_qsq(1:SIZE_HVV_CQSQ)
   integer H2wwCLambda_qsq(1:SIZE_HVV_CQSQ)

   double complex aTQGCcoupl(1:SIZE_ATQGC)


   ! MCFM declarations: Needs to be a verbatim copy of spinzerohiggs_anomcoupl.f
   integer AllowAnomalousCouplings
   integer distinguish_HWWcouplings
   logical EW_ZZH_prod_flag
   integer AnomalCouplPR
   integer AnomalCouplDK
   integer channeltoggle_stu ! 0, 1, 2 for s, t+u and s+t+u
   integer vvhvvtoggle_vbfvh ! 0, 1, 2 for VBF, VH and VB+VH

   integer cz_q1sq,cz_q2sq,cz_q12sq
   integer cw_q1sq,cw_q2sq,cw_q12sq
   integer c2z_q1sq,c2z_q2sq,c2z_q12sq
   integer c2w_q1sq,c2w_q2sq,c2w_q12sq

   double precision mb_4gen,mt_4gen

   double precision LambdaBSM,Lambda_Q
   double precision Lambda_zgs1
   double precision Lambda_z1,Lambda_z2,Lambda_z3,Lambda_z4
   double precision Lambda_z11,Lambda_z21,Lambda_z31,Lambda_z41
   double precision Lambda_z12,Lambda_z22,Lambda_z32,Lambda_z42
   double precision Lambda_z10,Lambda_z20,Lambda_z30,Lambda_z40
   double precision Lambda_w1,Lambda_w2,Lambda_w3,Lambda_w4
   double precision Lambda_w11,Lambda_w21,Lambda_w31,Lambda_w41
   double precision Lambda_w12,Lambda_w22,Lambda_w32,Lambda_w42
   double precision Lambda_w10,Lambda_w20,Lambda_w30,Lambda_w40

   double precision h2mass,h2width

   double precision Lambda2BSM,Lambda2_Q
   double precision Lambda2_zgs1
   double precision Lambda2_z1,Lambda2_z2,Lambda2_z3,Lambda2_z4
   double precision Lambda2_z11,Lambda2_z21,Lambda2_z31,Lambda2_z41
   double precision Lambda2_z12,Lambda2_z22,Lambda2_z32,Lambda2_z42
   double precision Lambda2_z10,Lambda2_z20,Lambda2_z30,Lambda2_z40
   double precision Lambda2_w1,Lambda2_w2,Lambda2_w3,Lambda2_w4
   double precision Lambda2_w11,Lambda2_w21,Lambda2_w31,Lambda2_w41
   double precision Lambda2_w12,Lambda2_w22,Lambda2_w32,Lambda2_w42
   double precision Lambda2_w10,Lambda2_w20,Lambda2_w30,Lambda2_w40

   double complex kappa_top,kappa_tilde_top
   double complex kappa_bot,kappa_tilde_bot
   double complex ghg2,ghg3,ghg4
   double complex kappa_4gen_top,kappa_tilde_4gen_top
   double complex kappa_4gen_bot,kappa_tilde_4gen_bot
   double complex ghg2_4gen,ghg3_4gen,ghg4_4gen

   double complex ghz1,ghz2,ghz3,ghz4
   double complex ghz1_prime,ghz2_prime,ghz3_prime,ghz4_prime
   double complex ghz1_prime2,ghz2_prime2,ghz3_prime2,ghz4_prime2
   double complex ghz1_prime3,ghz2_prime3,ghz3_prime3,ghz4_prime3
   double complex ghz1_prime4,ghz2_prime4,ghz3_prime4,ghz4_prime4
   double complex ghz1_prime5,ghz2_prime5,ghz3_prime5,ghz4_prime5
   double complex ghz1_prime6,ghz2_prime6,ghz3_prime6,ghz4_prime6
   double complex ghz1_prime7,ghz2_prime7,ghz3_prime7,ghz4_prime7

   double complex ghzgs1_prime2,ghzgs2,ghzgs3,ghzgs4
   double complex ghgsgs2,ghgsgs3,ghgsgs4

   double complex ghw1,ghw2,ghw3,ghw4
   double complex ghw1_prime,ghw2_prime,ghw3_prime,ghw4_prime
   double complex ghw1_prime2,ghw2_prime2,ghw3_prime2,ghw4_prime2
   double complex ghw1_prime3,ghw2_prime3,ghw3_prime3,ghw4_prime3
   double complex ghw1_prime4,ghw2_prime4,ghw3_prime4,ghw4_prime4
   double complex ghw1_prime5,ghw2_prime5,ghw3_prime5,ghw4_prime5
   double complex ghw1_prime6,ghw2_prime6,ghw3_prime6,ghw4_prime6
   double complex ghw1_prime7,ghw2_prime7,ghw3_prime7,ghw4_prime7


   double complex kappa2_top,kappa2_tilde_top
   double complex kappa2_bot,kappa2_tilde_bot
   double complex gh2g2,gh2g3,gh2g4
   double complex kappa2_4gen_top,kappa2_tilde_4gen_top
   double complex kappa2_4gen_bot,kappa2_tilde_4gen_bot
   double complex gh2g2_4gen,gh2g3_4gen,gh2g4_4gen

   double complex gh2z1,gh2z2,gh2z3,gh2z4
   double complex gh2z1_prime,gh2z2_prime,gh2z3_prime,gh2z4_prime
   double complex gh2z1_prime2,gh2z2_prime2,gh2z3_prime2,gh2z4_prime2
   double complex gh2z1_prime3,gh2z2_prime3,gh2z3_prime3,gh2z4_prime3
   double complex gh2z1_prime4,gh2z2_prime4,gh2z3_prime4,gh2z4_prime4
   double complex gh2z1_prime5,gh2z2_prime5,gh2z3_prime5,gh2z4_prime5
   double complex gh2z1_prime6,gh2z2_prime6,gh2z3_prime6,gh2z4_prime6
   double complex gh2z1_prime7,gh2z2_prime7,gh2z3_prime7,gh2z4_prime7

   double complex gh2zgs1_prime2,gh2zgs2,gh2zgs3,gh2zgs4
   double complex gh2gsgs2,gh2gsgs3,gh2gsgs4

   double complex gh2w1,gh2w2,gh2w3,gh2w4
   double complex gh2w1_prime,gh2w2_prime,gh2w3_prime,gh2w4_prime
   double complex gh2w1_prime2,gh2w2_prime2,gh2w3_prime2,gh2w4_prime2
   double complex gh2w1_prime3,gh2w2_prime3,gh2w3_prime3,gh2w4_prime3
   double complex gh2w1_prime4,gh2w2_prime4,gh2w3_prime4,gh2w4_prime4
   double complex gh2w1_prime5,gh2w2_prime5,gh2w3_prime5,gh2w4_prime5
   double complex gh2w1_prime6,gh2w2_prime6,gh2w3_prime6,gh2w4_prime6
   double complex gh2w1_prime7,gh2w2_prime7,gh2w3_prime7,gh2w4_prime7

!     anomalous couplings for triple and quartic gauge boson couplings: VVV, VVVV
!     notation wrt paper: dV_N=d^{NWW}*d_1^N, dP_N=d^{NWW}*d_2^N, dM_N=d^{NWW}*d_3^N, dFour_N=d^{NWW}*d_4^N, for N=Z,\gamma
!                         dZZWpWm = d^{ZZWW}*sw^2/cw^2, dZAWpWm = d^{Z\gammaWW}*sw/cw, dAAWpWm = d^{\gamma\gammaWW}
   double complex dV_A,dP_A,dM_A,dFour_A
   double complex dV_Z,dP_Z,dM_Z,dFour_Z
   double complex dZZWpWm,dZAWpWm,dAAWpWm
   double complex alpha_SMEW,cW


   common/spinzerohiggs_anomcoupl/     &
     AllowAnomalousCouplings,     &
     distinguish_HWWcouplings,     &
     EW_ZZH_prod_flag,     &
     AnomalCouplPR,AnomalCouplDK,     &
     channeltoggle_stu,vvhvvtoggle_vbfvh,     &
     cz_q1sq,cz_q2sq,cz_q12sq,     &
     cw_q1sq,cw_q2sq,cw_q12sq,     &
     c2z_q1sq,c2z_q2sq,c2z_q12sq,     &
     c2w_q1sq,c2w_q2sq,c2w_q12sq,     &

     mb_4gen,mt_4gen,     &

     LambdaBSM,Lambda_Q,     &
     Lambda_zgs1,     &
     Lambda_z1,Lambda_z2,Lambda_z3,Lambda_z4,     &
     Lambda_z11,Lambda_z21,Lambda_z31,Lambda_z41,     &
     Lambda_z12,Lambda_z22,Lambda_z32,Lambda_z42,     &
     Lambda_z10,Lambda_z20,Lambda_z30,Lambda_z40,     &
     Lambda_w1,Lambda_w2,Lambda_w3,Lambda_w4,     &
     Lambda_w11,Lambda_w21,Lambda_w31,Lambda_w41,     &
     Lambda_w12,Lambda_w22,Lambda_w32,Lambda_w42,     &
     Lambda_w10,Lambda_w20,Lambda_w30,Lambda_w40,     &

     h2mass,h2width,     &

     Lambda2BSM,Lambda2_Q,     &
     Lambda2_zgs1,     &
     Lambda2_z1,Lambda2_z2,Lambda2_z3,Lambda2_z4,     &
     Lambda2_z11,Lambda2_z21,Lambda2_z31,Lambda2_z41,     &
     Lambda2_z12,Lambda2_z22,Lambda2_z32,Lambda2_z42,     &
     Lambda2_z10,Lambda2_z20,Lambda2_z30,Lambda2_z40,     &
     Lambda2_w1,Lambda2_w2,Lambda2_w3,Lambda2_w4,     &
     Lambda2_w11,Lambda2_w21,Lambda2_w31,Lambda2_w41,     &
     Lambda2_w12,Lambda2_w22,Lambda2_w32,Lambda2_w42,     &
     Lambda2_w10,Lambda2_w20,Lambda2_w30,Lambda2_w40,     &


     kappa_top,kappa_tilde_top,     &
     kappa_bot,kappa_tilde_bot,     &
     ghg2,ghg3,ghg4,     &
     kappa_4gen_top,kappa_tilde_4gen_top,     &
     kappa_4gen_bot,kappa_tilde_4gen_bot,     &
     ghg2_4gen,ghg3_4gen,ghg4_4gen,     &

     ghz1,ghz2,ghz3,ghz4,     &
     ghz1_prime,ghz2_prime,ghz3_prime,ghz4_prime,     &
     ghz1_prime2,ghz2_prime2,ghz3_prime2,ghz4_prime2,     &
     ghz1_prime3,ghz2_prime3,ghz3_prime3,ghz4_prime3,     &
     ghz1_prime4,ghz2_prime4,ghz3_prime4,ghz4_prime4,     &
     ghz1_prime5,ghz2_prime5,ghz3_prime5,ghz4_prime5,     &
     ghz1_prime6,ghz2_prime6,ghz3_prime6,ghz4_prime6,     &
     ghz1_prime7,ghz2_prime7,ghz3_prime7,ghz4_prime7,     &

     ghzgs1_prime2,ghzgs2,ghzgs3,ghzgs4,     &
     ghgsgs2,ghgsgs3,ghgsgs4,     &

     ghw1,ghw2,ghw3,ghw4,     &
     ghw1_prime,ghw2_prime,ghw3_prime,ghw4_prime,     &
     ghw1_prime2,ghw2_prime2,ghw3_prime2,ghw4_prime2,     &
     ghw1_prime3,ghw2_prime3,ghw3_prime3,ghw4_prime3,     &
     ghw1_prime4,ghw2_prime4,ghw3_prime4,ghw4_prime4,     &
     ghw1_prime5,ghw2_prime5,ghw3_prime5,ghw4_prime5,     &
     ghw1_prime6,ghw2_prime6,ghw3_prime6,ghw4_prime6,     &
     ghw1_prime7,ghw2_prime7,ghw3_prime7,ghw4_prime7,     &


     kappa2_top,kappa2_tilde_top,     &
     kappa2_bot,kappa2_tilde_bot,     &
     gh2g2,gh2g3,gh2g4,     &
     kappa2_4gen_top,kappa2_tilde_4gen_top,     &
     kappa2_4gen_bot,kappa2_tilde_4gen_bot,     &
     gh2g2_4gen,gh2g3_4gen,gh2g4_4gen,     &

     gh2z1,gh2z2,gh2z3,gh2z4,     &
     gh2z1_prime,gh2z2_prime,gh2z3_prime,gh2z4_prime,     &
     gh2z1_prime2,gh2z2_prime2,gh2z3_prime2,gh2z4_prime2,     &
     gh2z1_prime3,gh2z2_prime3,gh2z3_prime3,gh2z4_prime3,     &
     gh2z1_prime4,gh2z2_prime4,gh2z3_prime4,gh2z4_prime4,     &
     gh2z1_prime5,gh2z2_prime5,gh2z3_prime5,gh2z4_prime5,     &
     gh2z1_prime6,gh2z2_prime6,gh2z3_prime6,gh2z4_prime6,     &
     gh2z1_prime7,gh2z2_prime7,gh2z3_prime7,gh2z4_prime7,     &

     gh2zgs1_prime2,gh2zgs2,gh2zgs3,gh2zgs4,     &
     gh2gsgs2,gh2gsgs3,gh2gsgs4,     &

     gh2w1,gh2w2,gh2w3,gh2w4,     &
     gh2w1_prime,gh2w2_prime,gh2w3_prime,gh2w4_prime,     &
     gh2w1_prime2,gh2w2_prime2,gh2w3_prime2,gh2w4_prime2,     &
     gh2w1_prime3,gh2w2_prime3,gh2w3_prime3,gh2w4_prime3,     &
     gh2w1_prime4,gh2w2_prime4,gh2w3_prime4,gh2w4_prime4,     &
     gh2w1_prime5,gh2w2_prime5,gh2w3_prime5,gh2w4_prime5,     &
     gh2w1_prime6,gh2w2_prime6,gh2w3_prime6,gh2w4_prime6,     &
     gh2w1_prime7,gh2w2_prime7,gh2w3_prime7,gh2w4_prime7,     &

     dV_A,dP_A,dM_A,dFour_A,                                  &
     dV_Z,dP_Z,dM_Z,dFour_Z,                                  &
     dZZWpWm,dZAWpWm,dAAWpWm,     &
     alpha_SMEW,cW


   ! Begin assignments
   AllowAnomalousCouplings = 1
   distinguish_HWWcouplings = separateWWZZcouplings
   EW_ZZH_prod_flag=.true.
   AnomalCouplPR=1
   AnomalCouplDK=1
   channeltoggle_stu=2 ! s=0/t+u=1/s+t+u=2
   vvhvvtoggle_vbfvh=2 ! vbf=0/vh=1/vbf+vh=2

   ! Common masses for fourth generation quarks
   mb_4gen = Hb4b4_mb_4gen
   mt_4gen = Ht4t4_mt_4gen

!   /***** REGULAR RESONANCE *****/
   LambdaBSM = HLambdaBSM
   Lambda_Q = HLambda_Q

   Lambda_zgs1 = HLambda_zgs1
   Lambda_z1 = HzzLambda(LambdaHIGGS_QSQ_VV_1)
   Lambda_z2 = HzzLambda(LambdaHIGGS_QSQ_VV_2)
   Lambda_z3 = HzzLambda(LambdaHIGGS_QSQ_VV_3)
   Lambda_z4 = HzzLambda(LambdaHIGGS_QSQ_VV_4)

   cz_q1sq = HzzCLambda_qsq(cLambdaHIGGS_VV_QSQ1)
   Lambda_z11 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1)
   Lambda_z21 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1)
   Lambda_z31 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1)
   Lambda_z41 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1)
   cz_q2sq = HzzCLambda_qsq(cLambdaHIGGS_VV_QSQ2)
   Lambda_z12 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2)
   Lambda_z22 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2)
   Lambda_z32 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2)
   Lambda_z42 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2)
   cz_q12sq = HzzCLambda_qsq(cLambdaHIGGS_VV_QSQ12)
   Lambda_z10 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12)
   Lambda_z20 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12)
   Lambda_z30 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12)
   Lambda_z40 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12)

   kappa_top = Httcoupl(gHIGGS_KAPPA)
   kappa_bot = Hbbcoupl(gHIGGS_KAPPA)
   kappa_tilde_top = Httcoupl(gHIGGS_KAPPA_TILDE)
   kappa_tilde_bot = Hbbcoupl(gHIGGS_KAPPA_TILDE)
   ghg2 = Hggcoupl(gHIGGS_GG_2)
   ghg3 = Hggcoupl(gHIGGS_GG_3)
   ghg4 = Hggcoupl(gHIGGS_GG_4)
   kappa_4gen_top = Ht4t4coupl(gHIGGS_KAPPA)
   kappa_4gen_bot = Hb4b4coupl(gHIGGS_KAPPA)
   kappa_tilde_4gen_top = Ht4t4coupl(gHIGGS_KAPPA_TILDE)
   kappa_tilde_4gen_bot = Hb4b4coupl(gHIGGS_KAPPA_TILDE)
   ghg2_4gen = Hg4g4coupl(gHIGGS_GG_2)
   ghg3_4gen = Hg4g4coupl(gHIGGS_GG_3)
   ghg4_4gen = Hg4g4coupl(gHIGGS_GG_4)

   ghz1 = Hzzcoupl(gHIGGS_VV_1)
   ghz2 = Hzzcoupl(gHIGGS_VV_2)
   ghz3 = Hzzcoupl(gHIGGS_VV_3)
   ghz4 = Hzzcoupl(gHIGGS_VV_4)
   ghz1_prime = Hzzcoupl(gHIGGS_VV_1_PRIME)
   ghz1_prime2 = Hzzcoupl(gHIGGS_VV_1_PRIME2)
   ghz1_prime3 = Hzzcoupl(gHIGGS_VV_1_PRIME3)
   ghz1_prime4 = Hzzcoupl(gHIGGS_VV_1_PRIME4)
   ghz1_prime5 = Hzzcoupl(gHIGGS_VV_1_PRIME5)
   ghz1_prime6 = Hzzcoupl(gHIGGS_VV_1_PRIME6)
   ghz1_prime7 = Hzzcoupl(gHIGGS_VV_1_PRIME7)
   ghz2_prime = Hzzcoupl(gHIGGS_VV_2_PRIME)
   ghz2_prime2 = Hzzcoupl(gHIGGS_VV_2_PRIME2)
   ghz2_prime3 = Hzzcoupl(gHIGGS_VV_2_PRIME3)
   ghz2_prime4 = Hzzcoupl(gHIGGS_VV_2_PRIME4)
   ghz2_prime5 = Hzzcoupl(gHIGGS_VV_2_PRIME5)
   ghz2_prime6 = Hzzcoupl(gHIGGS_VV_2_PRIME6)
   ghz2_prime7 = Hzzcoupl(gHIGGS_VV_2_PRIME7)
   ghz3_prime = Hzzcoupl(gHIGGS_VV_3_PRIME)
   ghz3_prime2 = Hzzcoupl(gHIGGS_VV_3_PRIME2)
   ghz3_prime3 = Hzzcoupl(gHIGGS_VV_3_PRIME3)
   ghz3_prime4 = Hzzcoupl(gHIGGS_VV_3_PRIME4)
   ghz3_prime5 = Hzzcoupl(gHIGGS_VV_3_PRIME5)
   ghz3_prime6 = Hzzcoupl(gHIGGS_VV_3_PRIME6)
   ghz3_prime7 = Hzzcoupl(gHIGGS_VV_3_PRIME7)
   ghz4_prime = Hzzcoupl(gHIGGS_VV_4_PRIME)
   ghz4_prime2 = Hzzcoupl(gHIGGS_VV_4_PRIME2)
   ghz4_prime3 = Hzzcoupl(gHIGGS_VV_4_PRIME3)
   ghz4_prime4 = Hzzcoupl(gHIGGS_VV_4_PRIME4)
   ghz4_prime5 = Hzzcoupl(gHIGGS_VV_4_PRIME5)
   ghz4_prime6 = Hzzcoupl(gHIGGS_VV_4_PRIME6)
   ghz4_prime7 = Hzzcoupl(gHIGGS_VV_4_PRIME7)

   ghzgs1_prime2 = Hzzcoupl(gHIGGS_ZA_1_PRIME2)
   ghzgs2 = Hzzcoupl(gHIGGS_ZA_2)
   ghzgs3 = Hzzcoupl(gHIGGS_ZA_3)
   ghzgs4 = Hzzcoupl(gHIGGS_ZA_4)
   ghgsgs2 = Hzzcoupl(gHIGGS_AA_2)
   ghgsgs3 = Hzzcoupl(gHIGGS_AA_3)
   ghgsgs4 = Hzzcoupl(gHIGGS_AA_4)

   if (distinguish_HWWcouplings .eq. 1) then
      Lambda_w1 = HwwLambda(LambdaHIGGS_QSQ_VV_1)
      Lambda_w2 = HwwLambda(LambdaHIGGS_QSQ_VV_2)
      Lambda_w3 = HwwLambda(LambdaHIGGS_QSQ_VV_3)
      Lambda_w4 = HwwLambda(LambdaHIGGS_QSQ_VV_4)

      cw_q1sq = HwwCLambda_qsq(cLambdaHIGGS_VV_QSQ1)
      Lambda_w11 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1)
      Lambda_w21 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1)
      Lambda_w31 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1)
      Lambda_w41 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1)
      cw_q2sq = HwwCLambda_qsq(cLambdaHIGGS_VV_QSQ2)
      Lambda_w12 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2)
      Lambda_w22 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2)
      Lambda_w32 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2)
      Lambda_w42 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2)
      cw_q12sq = HwwCLambda_qsq(cLambdaHIGGS_VV_QSQ12)
      Lambda_w10 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12)
      Lambda_w20 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12)
      Lambda_w30 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12)
      Lambda_w40 = HwwLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12)

      ghw1 = Hwwcoupl(gHIGGS_VV_1)
      ghw2 = Hwwcoupl(gHIGGS_VV_2)
      ghw3 = Hwwcoupl(gHIGGS_VV_3)
      ghw4 = Hwwcoupl(gHIGGS_VV_4)
      ghw1_prime = Hwwcoupl(gHIGGS_VV_1_PRIME)
      ghw1_prime2 = Hwwcoupl(gHIGGS_VV_1_PRIME2)
      ghw1_prime3 = Hwwcoupl(gHIGGS_VV_1_PRIME3)
      ghw1_prime4 = Hwwcoupl(gHIGGS_VV_1_PRIME4)
      ghw1_prime5 = Hwwcoupl(gHIGGS_VV_1_PRIME5)
      ghw1_prime6 = Hwwcoupl(gHIGGS_VV_1_PRIME6)
      ghw1_prime7 = Hwwcoupl(gHIGGS_VV_1_PRIME7)
      ghw2_prime = Hwwcoupl(gHIGGS_VV_2_PRIME)
      ghw2_prime2 = Hwwcoupl(gHIGGS_VV_2_PRIME2)
      ghw2_prime3 = Hwwcoupl(gHIGGS_VV_2_PRIME3)
      ghw2_prime4 = Hwwcoupl(gHIGGS_VV_2_PRIME4)
      ghw2_prime5 = Hwwcoupl(gHIGGS_VV_2_PRIME5)
      ghw2_prime6 = Hwwcoupl(gHIGGS_VV_2_PRIME6)
      ghw2_prime7 = Hwwcoupl(gHIGGS_VV_2_PRIME7)
      ghw3_prime = Hwwcoupl(gHIGGS_VV_3_PRIME)
      ghw3_prime2 = Hwwcoupl(gHIGGS_VV_3_PRIME2)
      ghw3_prime3 = Hwwcoupl(gHIGGS_VV_3_PRIME3)
      ghw3_prime4 = Hwwcoupl(gHIGGS_VV_3_PRIME4)
      ghw3_prime5 = Hwwcoupl(gHIGGS_VV_3_PRIME5)
      ghw3_prime6 = Hwwcoupl(gHIGGS_VV_3_PRIME6)
      ghw3_prime7 = Hwwcoupl(gHIGGS_VV_3_PRIME7)
      ghw4_prime = Hwwcoupl(gHIGGS_VV_4_PRIME)
      ghw4_prime2 = Hwwcoupl(gHIGGS_VV_4_PRIME2)
      ghw4_prime3 = Hwwcoupl(gHIGGS_VV_4_PRIME3)
      ghw4_prime4 = Hwwcoupl(gHIGGS_VV_4_PRIME4)
      ghw4_prime5 = Hwwcoupl(gHIGGS_VV_4_PRIME5)
      ghw4_prime6 = Hwwcoupl(gHIGGS_VV_4_PRIME6)
      ghw4_prime7 = Hwwcoupl(gHIGGS_VV_4_PRIME7)

   else
      Lambda_w1 = HzzLambda(LambdaHIGGS_QSQ_VV_1)
      Lambda_w2 = HzzLambda(LambdaHIGGS_QSQ_VV_2)
      Lambda_w3 = HzzLambda(LambdaHIGGS_QSQ_VV_3)
      Lambda_w4 = HzzLambda(LambdaHIGGS_QSQ_VV_4)

      cw_q1sq = HzzCLambda_qsq(cLambdaHIGGS_VV_QSQ1)
      Lambda_w11 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1)
      Lambda_w21 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1)
      Lambda_w31 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1)
      Lambda_w41 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1)
      cw_q2sq = HzzCLambda_qsq(cLambdaHIGGS_VV_QSQ2)
      Lambda_w12 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2)
      Lambda_w22 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2)
      Lambda_w32 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2)
      Lambda_w42 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2)
      cw_q12sq = HzzCLambda_qsq(cLambdaHIGGS_VV_QSQ12)
      Lambda_w10 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12)
      Lambda_w20 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12)
      Lambda_w30 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12)
      Lambda_w40 = HzzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12)

      ghw1 = Hzzcoupl(gHIGGS_VV_1)
      ghw2 = Hzzcoupl(gHIGGS_VV_2)
      ghw3 = Hzzcoupl(gHIGGS_VV_3)
      ghw4 = Hzzcoupl(gHIGGS_VV_4)
      ghw1_prime = Hzzcoupl(gHIGGS_VV_1_PRIME)
      ghw1_prime2 = Hzzcoupl(gHIGGS_VV_1_PRIME2)
      ghw1_prime3 = Hzzcoupl(gHIGGS_VV_1_PRIME3)
      ghw1_prime4 = Hzzcoupl(gHIGGS_VV_1_PRIME4)
      ghw1_prime5 = Hzzcoupl(gHIGGS_VV_1_PRIME5)
      ghw1_prime6 = Hzzcoupl(gHIGGS_VV_1_PRIME6)
      ghw1_prime7 = Hzzcoupl(gHIGGS_VV_1_PRIME7)
      ghw2_prime = Hzzcoupl(gHIGGS_VV_2_PRIME)
      ghw2_prime2 = Hzzcoupl(gHIGGS_VV_2_PRIME2)
      ghw2_prime3 = Hzzcoupl(gHIGGS_VV_2_PRIME3)
      ghw2_prime4 = Hzzcoupl(gHIGGS_VV_2_PRIME4)
      ghw2_prime5 = Hzzcoupl(gHIGGS_VV_2_PRIME5)
      ghw2_prime6 = Hzzcoupl(gHIGGS_VV_2_PRIME6)
      ghw2_prime7 = Hzzcoupl(gHIGGS_VV_2_PRIME7)
      ghw3_prime = Hzzcoupl(gHIGGS_VV_3_PRIME)
      ghw3_prime2 = Hzzcoupl(gHIGGS_VV_3_PRIME2)
      ghw3_prime3 = Hzzcoupl(gHIGGS_VV_3_PRIME3)
      ghw3_prime4 = Hzzcoupl(gHIGGS_VV_3_PRIME4)
      ghw3_prime5 = Hzzcoupl(gHIGGS_VV_3_PRIME5)
      ghw3_prime6 = Hzzcoupl(gHIGGS_VV_3_PRIME6)
      ghw3_prime7 = Hzzcoupl(gHIGGS_VV_3_PRIME7)
      ghw4_prime = Hzzcoupl(gHIGGS_VV_4_PRIME)
      ghw4_prime2 = Hzzcoupl(gHIGGS_VV_4_PRIME2)
      ghw4_prime3 = Hzzcoupl(gHIGGS_VV_4_PRIME3)
      ghw4_prime4 = Hzzcoupl(gHIGGS_VV_4_PRIME4)
      ghw4_prime5 = Hzzcoupl(gHIGGS_VV_4_PRIME5)
      ghw4_prime6 = Hzzcoupl(gHIGGS_VV_4_PRIME6)
      ghw4_prime7 = Hzzcoupl(gHIGGS_VV_4_PRIME7)
   endif
!   /***** END REGULAR RESONANCE *****/



!   /***** SECOND RESONANCE *****/
   h2mass= h2mass_in
   h2width = h2width_in

   Lambda2BSM = H2LambdaBSM
   Lambda2_Q = H2Lambda_Q

   Lambda2_zgs1 = H2Lambda_zgs1
   Lambda2_z1 = H2zzLambda(LambdaHIGGS_QSQ_VV_1)
   Lambda2_z2 = H2zzLambda(LambdaHIGGS_QSQ_VV_2)
   Lambda2_z3 = H2zzLambda(LambdaHIGGS_QSQ_VV_3)
   Lambda2_z4 = H2zzLambda(LambdaHIGGS_QSQ_VV_4)

   c2z_q1sq = H2zzCLambda_qsq(cLambdaHIGGS_VV_QSQ1)
   Lambda2_z11 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1)
   Lambda2_z21 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1)
   Lambda2_z31 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1)
   Lambda2_z41 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1)
   c2z_q2sq = H2zzCLambda_qsq(cLambdaHIGGS_VV_QSQ2)
   Lambda2_z12 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2)
   Lambda2_z22 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2)
   Lambda2_z32 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2)
   Lambda2_z42 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2)
   c2z_q12sq = H2zzCLambda_qsq(cLambdaHIGGS_VV_QSQ12)
   Lambda2_z10 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12)
   Lambda2_z20 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12)
   Lambda2_z30 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12)
   Lambda2_z40 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12)

   kappa2_top = H2ttcoupl(gHIGGS_KAPPA)
   kappa2_bot = H2bbcoupl(gHIGGS_KAPPA)
   kappa2_tilde_top = H2ttcoupl(gHIGGS_KAPPA_TILDE)
   kappa2_tilde_bot = H2bbcoupl(gHIGGS_KAPPA_TILDE)
   gh2g2 = H2ggcoupl(gHIGGS_GG_2)
   gh2g3 = H2ggcoupl(gHIGGS_GG_3)
   gh2g4 = H2ggcoupl(gHIGGS_GG_4)
   kappa2_4gen_top = H2t4t4coupl(gHIGGS_KAPPA)
   kappa2_4gen_bot = H2b4b4coupl(gHIGGS_KAPPA)
   kappa2_tilde_4gen_top = H2t4t4coupl(gHIGGS_KAPPA_TILDE)
   kappa2_tilde_4gen_bot = H2b4b4coupl(gHIGGS_KAPPA_TILDE)
   gh2g2_4gen = H2g4g4coupl(gHIGGS_GG_2)
   gh2g3_4gen = H2g4g4coupl(gHIGGS_GG_3)
   gh2g4_4gen = H2g4g4coupl(gHIGGS_GG_4)

   gh2z1 = H2zzcoupl(gHIGGS_VV_1)
   gh2z2 = H2zzcoupl(gHIGGS_VV_2)
   gh2z3 = H2zzcoupl(gHIGGS_VV_3)
   gh2z4 = H2zzcoupl(gHIGGS_VV_4)
   gh2z1_prime = H2zzcoupl(gHIGGS_VV_1_PRIME)
   gh2z1_prime2 = H2zzcoupl(gHIGGS_VV_1_PRIME2)
   gh2z1_prime3 = H2zzcoupl(gHIGGS_VV_1_PRIME3)
   gh2z1_prime4 = H2zzcoupl(gHIGGS_VV_1_PRIME4)
   gh2z1_prime5 = H2zzcoupl(gHIGGS_VV_1_PRIME5)
   gh2z1_prime6 = H2zzcoupl(gHIGGS_VV_1_PRIME6)
   gh2z1_prime7 = H2zzcoupl(gHIGGS_VV_1_PRIME7)
   gh2z2_prime = H2zzcoupl(gHIGGS_VV_2_PRIME)
   gh2z2_prime2 = H2zzcoupl(gHIGGS_VV_2_PRIME2)
   gh2z2_prime3 = H2zzcoupl(gHIGGS_VV_2_PRIME3)
   gh2z2_prime4 = H2zzcoupl(gHIGGS_VV_2_PRIME4)
   gh2z2_prime5 = H2zzcoupl(gHIGGS_VV_2_PRIME5)
   gh2z2_prime6 = H2zzcoupl(gHIGGS_VV_2_PRIME6)
   gh2z2_prime7 = H2zzcoupl(gHIGGS_VV_2_PRIME7)
   gh2z3_prime = H2zzcoupl(gHIGGS_VV_3_PRIME)
   gh2z3_prime2 = H2zzcoupl(gHIGGS_VV_3_PRIME2)
   gh2z3_prime3 = H2zzcoupl(gHIGGS_VV_3_PRIME3)
   gh2z3_prime4 = H2zzcoupl(gHIGGS_VV_3_PRIME4)
   gh2z3_prime5 = H2zzcoupl(gHIGGS_VV_3_PRIME5)
   gh2z3_prime6 = H2zzcoupl(gHIGGS_VV_3_PRIME6)
   gh2z3_prime7 = H2zzcoupl(gHIGGS_VV_3_PRIME7)
   gh2z4_prime = H2zzcoupl(gHIGGS_VV_4_PRIME)
   gh2z4_prime2 = H2zzcoupl(gHIGGS_VV_4_PRIME2)
   gh2z4_prime3 = H2zzcoupl(gHIGGS_VV_4_PRIME3)
   gh2z4_prime4 = H2zzcoupl(gHIGGS_VV_4_PRIME4)
   gh2z4_prime5 = H2zzcoupl(gHIGGS_VV_4_PRIME5)
   gh2z4_prime6 = H2zzcoupl(gHIGGS_VV_4_PRIME6)
   gh2z4_prime7 = H2zzcoupl(gHIGGS_VV_4_PRIME7)

   gh2zgs1_prime2 = H2zzcoupl(gHIGGS_ZA_1_PRIME2)
   gh2zgs2 = H2zzcoupl(gHIGGS_ZA_2)
   gh2zgs3 = H2zzcoupl(gHIGGS_ZA_3)
   gh2zgs4 = H2zzcoupl(gHIGGS_ZA_4)
   gh2gsgs2 = H2zzcoupl(gHIGGS_AA_2)
   gh2gsgs3 = H2zzcoupl(gHIGGS_AA_3)
   gh2gsgs4 = H2zzcoupl(gHIGGS_AA_4)

   if (distinguish_Hwwcouplings .eq. 1) then
      Lambda2_w1 = H2wwLambda(LambdaHIGGS_QSQ_VV_1)
      Lambda2_w2 = H2wwLambda(LambdaHIGGS_QSQ_VV_2)
      Lambda2_w3 = H2wwLambda(LambdaHIGGS_QSQ_VV_3)
      Lambda2_w4 = H2wwLambda(LambdaHIGGS_QSQ_VV_4)

      c2w_q1sq = H2wwCLambda_qsq(cLambdaHIGGS_VV_QSQ1)
      Lambda2_w11 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1)
      Lambda2_w21 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1)
      Lambda2_w31 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1)
      Lambda2_w41 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1)
      c2w_q2sq = H2wwCLambda_qsq(cLambdaHIGGS_VV_QSQ2)
      Lambda2_w12 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2)
      Lambda2_w22 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2)
      Lambda2_w32 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2)
      Lambda2_w42 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2)
      c2w_q12sq = H2wwCLambda_qsq(cLambdaHIGGS_VV_QSQ12)
      Lambda2_w10 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12)
      Lambda2_w20 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12)
      Lambda2_w30 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12)
      Lambda2_w40 = H2wwLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12)

      gh2w1 = H2wwcoupl(gHIGGS_VV_1)
      gh2w2 = H2wwcoupl(gHIGGS_VV_2)
      gh2w3 = H2wwcoupl(gHIGGS_VV_3)
      gh2w4 = H2wwcoupl(gHIGGS_VV_4)
      gh2w1_prime = H2wwcoupl(gHIGGS_VV_1_PRIME)
      gh2w1_prime2 = H2wwcoupl(gHIGGS_VV_1_PRIME2)
      gh2w1_prime3 = H2wwcoupl(gHIGGS_VV_1_PRIME3)
      gh2w1_prime4 = H2wwcoupl(gHIGGS_VV_1_PRIME4)
      gh2w1_prime5 = H2wwcoupl(gHIGGS_VV_1_PRIME5)
      gh2w1_prime6 = H2wwcoupl(gHIGGS_VV_1_PRIME6)
      gh2w1_prime7 = H2wwcoupl(gHIGGS_VV_1_PRIME7)
      gh2w2_prime = H2wwcoupl(gHIGGS_VV_2_PRIME)
      gh2w2_prime2 = H2wwcoupl(gHIGGS_VV_2_PRIME2)
      gh2w2_prime3 = H2wwcoupl(gHIGGS_VV_2_PRIME3)
      gh2w2_prime4 = H2wwcoupl(gHIGGS_VV_2_PRIME4)
      gh2w2_prime5 = H2wwcoupl(gHIGGS_VV_2_PRIME5)
      gh2w2_prime6 = H2wwcoupl(gHIGGS_VV_2_PRIME6)
      gh2w2_prime7 = H2wwcoupl(gHIGGS_VV_2_PRIME7)
      gh2w3_prime = H2wwcoupl(gHIGGS_VV_3_PRIME)
      gh2w3_prime2 = H2wwcoupl(gHIGGS_VV_3_PRIME2)
      gh2w3_prime3 = H2wwcoupl(gHIGGS_VV_3_PRIME3)
      gh2w3_prime4 = H2wwcoupl(gHIGGS_VV_3_PRIME4)
      gh2w3_prime5 = H2wwcoupl(gHIGGS_VV_3_PRIME5)
      gh2w3_prime6 = H2wwcoupl(gHIGGS_VV_3_PRIME6)
      gh2w3_prime7 = H2wwcoupl(gHIGGS_VV_3_PRIME7)
      gh2w4_prime = H2wwcoupl(gHIGGS_VV_4_PRIME)
      gh2w4_prime2 = H2wwcoupl(gHIGGS_VV_4_PRIME2)
      gh2w4_prime3 = H2wwcoupl(gHIGGS_VV_4_PRIME3)
      gh2w4_prime4 = H2wwcoupl(gHIGGS_VV_4_PRIME4)
      gh2w4_prime5 = H2wwcoupl(gHIGGS_VV_4_PRIME5)
      gh2w4_prime6 = H2wwcoupl(gHIGGS_VV_4_PRIME6)
      gh2w4_prime7 = H2wwcoupl(gHIGGS_VV_4_PRIME7)

   else
      Lambda2_w1 = H2zzLambda(LambdaHIGGS_QSQ_VV_1)
      Lambda2_w2 = H2zzLambda(LambdaHIGGS_QSQ_VV_2)
      Lambda2_w3 = H2zzLambda(LambdaHIGGS_QSQ_VV_3)
      Lambda2_w4 = H2zzLambda(LambdaHIGGS_QSQ_VV_4)

      c2w_q1sq = H2zzCLambda_qsq(cLambdaHIGGS_VV_QSQ1)
      Lambda2_w11 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1)
      Lambda2_w21 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1)
      Lambda2_w31 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1)
      Lambda2_w41 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1)
      c2w_q2sq = H2zzCLambda_qsq(cLambdaHIGGS_VV_QSQ2)
      Lambda2_w12 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2)
      Lambda2_w22 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2)
      Lambda2_w32 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2)
      Lambda2_w42 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2)
      c2w_q12sq = H2zzCLambda_qsq(cLambdaHIGGS_VV_QSQ12)
      Lambda2_w10 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12)
      Lambda2_w20 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12)
      Lambda2_w30 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12)
      Lambda2_w40 = H2zzLambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12)

      gh2w1 = H2zzcoupl(gHIGGS_VV_1)
      gh2w2 = H2zzcoupl(gHIGGS_VV_2)
      gh2w3 = H2zzcoupl(gHIGGS_VV_3)
      gh2w4 = H2zzcoupl(gHIGGS_VV_4)
      gh2w1_prime = H2zzcoupl(gHIGGS_VV_1_PRIME)
      gh2w1_prime2 = H2zzcoupl(gHIGGS_VV_1_PRIME2)
      gh2w1_prime3 = H2zzcoupl(gHIGGS_VV_1_PRIME3)
      gh2w1_prime4 = H2zzcoupl(gHIGGS_VV_1_PRIME4)
      gh2w1_prime5 = H2zzcoupl(gHIGGS_VV_1_PRIME5)
      gh2w1_prime6 = H2zzcoupl(gHIGGS_VV_1_PRIME6)
      gh2w1_prime7 = H2zzcoupl(gHIGGS_VV_1_PRIME7)
      gh2w2_prime = H2zzcoupl(gHIGGS_VV_2_PRIME)
      gh2w2_prime2 = H2zzcoupl(gHIGGS_VV_2_PRIME2)
      gh2w2_prime3 = H2zzcoupl(gHIGGS_VV_2_PRIME3)
      gh2w2_prime4 = H2zzcoupl(gHIGGS_VV_2_PRIME4)
      gh2w2_prime5 = H2zzcoupl(gHIGGS_VV_2_PRIME5)
      gh2w2_prime6 = H2zzcoupl(gHIGGS_VV_2_PRIME6)
      gh2w2_prime7 = H2zzcoupl(gHIGGS_VV_2_PRIME7)
      gh2w3_prime = H2zzcoupl(gHIGGS_VV_3_PRIME)
      gh2w3_prime2 = H2zzcoupl(gHIGGS_VV_3_PRIME2)
      gh2w3_prime3 = H2zzcoupl(gHIGGS_VV_3_PRIME3)
      gh2w3_prime4 = H2zzcoupl(gHIGGS_VV_3_PRIME4)
      gh2w3_prime5 = H2zzcoupl(gHIGGS_VV_3_PRIME5)
      gh2w3_prime6 = H2zzcoupl(gHIGGS_VV_3_PRIME6)
      gh2w3_prime7 = H2zzcoupl(gHIGGS_VV_3_PRIME7)
      gh2w4_prime = H2zzcoupl(gHIGGS_VV_4_PRIME)
      gh2w4_prime2 = H2zzcoupl(gHIGGS_VV_4_PRIME2)
      gh2w4_prime3 = H2zzcoupl(gHIGGS_VV_4_PRIME3)
      gh2w4_prime4 = H2zzcoupl(gHIGGS_VV_4_PRIME4)
      gh2w4_prime5 = H2zzcoupl(gHIGGS_VV_4_PRIME5)
      gh2w4_prime6 = H2zzcoupl(gHIGGS_VV_4_PRIME6)
      gh2w4_prime7 = H2zzcoupl(gHIGGS_VV_4_PRIME7)
   endif
!   /***** END SECOND RESONANCE *****/

!   /***** aTQGC *****/
   dV_A = aTQGCcoupl(gATQGC_dVA)
   dP_A = aTQGCcoupl(gATQGC_dPA)
   dM_A = aTQGCcoupl(gATQGC_dMA)
   dFour_A = aTQGCcoupl(gATQGC_dFourA)

   dV_Z = aTQGCcoupl(gATQGC_dVZ)
   dP_Z = aTQGCcoupl(gATQGC_dPZ)
   dM_Z = aTQGCcoupl(gATQGC_dMZ)
   dFour_Z = aTQGCcoupl(gATQGC_dFourZ)

   dZZWpWm = aTQGCcoupl(gATQGC_dZZWpWm)
   dZAWpWm = aTQGCcoupl(gATQGC_dZAWpWm)
   dAAWpWm = aTQGCcoupl(gATQGC_dAAWpWm)
   alpha_SMEW = aTQGCcoupl(gAlpha_SMEW)
   cW = aTQGCcoupl(gCW)
!   /***** END aTQGC *****/

   return
end subroutine

subroutine Init_MCFMCommon_ewscheme()
   implicit none
   integer ewscheme
   common/ewscheme/ewscheme
   ewscheme=3
end subroutine

subroutine Init_MCFMCommon_ewinput(Gf_inp_in,aemmz_inp_in,xw_inp_in,wmass_inp_in,zmass_inp_in)
   implicit none
   double precision Gf_inp_in,aemmz_inp_in,xw_inp_in,wmass_inp_in,zmass_inp_in
   double precision Gf_inp,aemmz_inp,xw_inp,wmass_inp,zmass_inp
   common/ewinput/Gf_inp,aemmz_inp,xw_inp,wmass_inp,zmass_inp
   Gf_inp=Gf_inp_in
   aemmz_inp=aemmz_inp_in
   xw_inp=xw_inp_in
   wmass_inp=wmass_inp_in
   zmass_inp=zmass_inp_in
end subroutine

subroutine Init_MCFMCommon_ql()
   implicit none
   logical qlfirst
   common/qlfirst/qlfirst
   qlfirst=.true.
   call qlinit()
   qlfirst=.false.
end subroutine


function MCFMParticleLabel(pid, useQJ, useExtendedConventions)
   use ModParameters
   implicit none
   character*2 MCFMParticleLabel
   integer, intent(in) :: pid
   logical :: useQJ, useExtendedConventions
   if (pid.eq.0) then
      MCFMParticleLabel='pp'
      if (useQJ) then
         MCFMParticleLabel='qj'
      endif
   else if (pid.eq.Glu_) then
      MCFMParticleLabel='ig'
   else if (pid.eq.Dn_) then
      MCFMParticleLabel='dq'
   else if (pid.eq.Up_) then
      MCFMParticleLabel='uq'
   else if (pid.eq.Str_) then
      MCFMParticleLabel='sq'
   else if (pid.eq.Chm_) then
      MCFMParticleLabel='cq'
   else if (pid.eq.Bot_) then
      MCFMParticleLabel='bq'
   else if (pid.eq.ADn_) then
      MCFMParticleLabel='da'
   else if (pid.eq.AUp_) then
      MCFMParticleLabel='ua'
   else if (pid.eq.AStr_) then
      MCFMParticleLabel='sa'
   else if (pid.eq.AChm_) then
      MCFMParticleLabel='ca'
   else if (pid.eq.ABot_) then
      MCFMParticleLabel='ba'
   else if (abs(pid).eq.abs(Top_)) then
      MCFMParticleLabel='qj' ! No tops
   else if (pid.eq.ElM_) then
      MCFMParticleLabel='el'
   else if (pid.eq.MuM_) then
      MCFMParticleLabel='ml'
   else if (pid.eq.TaM_) then
      MCFMParticleLabel='tl'
   else if (pid.eq.ElP_) then
      MCFMParticleLabel='ea'
   else if (pid.eq.MuP_) then
      MCFMParticleLabel='ma'
   else if (pid.eq.TaP_) then
      MCFMParticleLabel='ta'
   else if (isANeutrino(pid)) then
      if (.not.useExtendedConventions) then
         if (pid.eq.NuE_ .or. pid.eq.NuM_ .or. pid.eq.NuT_) then
            MCFMParticleLabel='nl'
         else
            MCFMParticleLabel='na'
         endif
      else
         if (pid.eq.NuE_) then
            MCFMParticleLabel='ne'
         else if (pid.eq.NuM_) then
            MCFMParticleLabel='nm'
         else if (pid.eq.NuT_) then
            MCFMParticleLabel='nt'
         else if (pid.eq.ANuE_) then
            MCFMParticleLabel='ke'
         else if (pid.eq.ANuM_) then
            MCFMParticleLabel='km'
         else if (pid.eq.ANuT_) then
            MCFMParticleLabel='kt'
         endif
      endif
   else
      MCFMParticleLabel='  '
   endif
end function
subroutine SetupParticleLabels(pid_MCFM,imin,imax, useQJ, useExtendedConventions)
   implicit none
   integer, intent(in) :: pid_MCFM(1:mxpart)
   integer :: i,imin,imax
   logical :: useQJ, useExtendedConventions
   ! MCFM declarations
   character*2 plabel(mxpart)
   common/plabel/plabel

   if (imin .lt. 1) imin=1
   if (imax .gt. mxpart) imax=mxpart
   do i=imin,imax
      plabel(i)=MCFMParticleLabel(pid_MCFM(i), useQJ, useExtendedConventions)
   enddo
end subroutine

! This is so sketchy
subroutine Set_MCFMCommon_DecayZCouple_Wrapper(idferm,whichZ)
use ModMisc
use ModParameters
implicit none
integer, intent(in) :: idferm
integer, intent(in) :: whichZ
logical :: isZlep,isZnu,isZup,isZdn
   if(idferm.eq.0) then
      call Error("Set_MCFMCommon_DecayZCouple_Wrapper: idferm=0 is not allowed.")
   endif
   isZlep = IsALepton(idferm)
   isZnu = IsANeutrino(idferm)
   isZdn = IsDownTypeQuark(idferm)
   isZup = IsUpTypeQuark(idferm)
   call Set_MCFMCommon_DecayZCouple(isZlep, isZnu, isZup, isZdn, whichZ)
end subroutine

subroutine Set_MCFMCommon_DecayZCouple(isZlep, isZnu, isZup, isZdn, ip)
logical, intent(in) :: isZlep, isZnu, isZup, isZdn
integer, intent(in) :: ip
! Most of these should already be set when coupling() is called.
double precision Q(-nf:nf),tau(-nf:nf)
common/ewcharge/Q,tau
double precision l(nf),r(nf),le,ln,re,rn,sin2w,q1,l1,r1,q2,l2,r2
common/zcouple/l,r,q1,l1,r1,q2,l2,r2,le,ln,re,rn,sin2w
   if (ip.eq.1) then
      if (isZnu) then
         l1=ln;r1=rn;q1=0d0
      endif
      if (isZlep) then
         l1=le;r1=re;q1=-1d0
      endif
      if (isZdn) then
         l1=l(1);r1=r(1);q1=q(1)
      endif
      if (isZup) then
         l1=l(2);r1=r(2);q1=q(2)
      endif
   else if (ip.eq.2) then
      if (isZnu) then
         l2=ln;r2=rn;q2=0d0
      endif
      if (isZlep) then
         l2=le;r2=re;q2=-1d0
      endif
      if (isZdn) then
         l2=l(1);r2=r(1);q2=q(1)
      endif
      if (isZup) then
         l2=l(2);r2=r(2);q2=q(2)
      endif
   endif
end subroutine


subroutine Set_MCFMQCDCoupl_QCDCouplings(as_inp,asmz_inp)
use ModParameters, only : pi
double precision as_inp,asmz_inp
double precision gsq,as,ason2pi,ason4pi
common/qcdcouple/gsq,as,ason2pi,ason4pi
   as = as_inp
   gsq = 4.0*pi*as
   ason2pi = as/(2d0*pi)
   ason4pi = as/(4d0*pi)
end subroutine



! Record ModParameters variables into arrays
! to be used by similar Set* functions to set MCFM variables.
! Doing it this way allows us to pass a zillion arguments (e.g. vvcoupl length)
subroutine GetColliderEnergy(sqrts)
   use ModParameters
   implicit none
   double precision, intent(out) :: sqrts
   sqrts = Collider_Energy/GeV
end subroutine



subroutine GetMassesWidths( &
   md_in, mu_in, ms_in, mc_in, mb_in, mt_in, &
   mel_in, mmu_in, mtau_in, &
   hmass_in, hwidth_in, &
   h2mass_in, h2width_in, &
   wmass_in, wwidth_in, &
   zmass_in, zwidth_in, &
   twidth_in, &
   tauwidth_in &
   )
   use ModParameters
   implicit none
   double precision, intent(out) :: &
   md_in, mu_in, ms_in, mc_in, mb_in, mt_in, &
   mel_in, mmu_in, mtau_in, &
   hmass_in, hwidth_in, &
   h2mass_in, h2width_in, &
   wmass_in, wwidth_in, &
   zmass_in, zwidth_in, &
   twidth_in, &
   tauwidth_in

   md_in = getMass(Dn_)/GeV
   mu_in = getMass(Up_)/GeV
   ms_in = getMass(Str_)/GeV
   mc_in = getMass(Chm_)/GeV
   mb_in = getMass(Bot_)/GeV
   mt_in = getMass(Top_)/GeV
   twidth_in = getDecayWidth(Top_)/GeV

   mel_in = getMass(ElM_)/GeV
   mmu_in = getMass(MuM_)/GeV
   mtau_in = getMass(TaM_)/GeV
   tauwidth_in = getDecayWidth(TaM_)/GeV

   wmass_in = getMass(Wp_)/GeV
   wwidth_in = getDecayWidth(Wp_)/GeV
   zmass_in = getMass(Z0_)/GeV
   zwidth_in = getDecayWidth(Z0_)/GeV

   hmass_in = getHiggsMass(1)/GeV
   hwidth_in = getHiggsDecayWidth(1)/GeV
   h2mass_in = getHiggsMass(2)/GeV
   h2width_in = getHiggsDecayWidth(2)/GeV
end subroutine



subroutine GetGen4QuarkMasses(Hb4b4_mb_4gen,Ht4t4_mt_4gen)
   use ModMisc
   use ModParameters
   implicit none
   double precision Hb4b4_mb_4gen
   double precision Ht4t4_mt_4gen

   Hb4b4_mb_4gen = m_bot_4gen
   Ht4t4_mt_4gen = m_top_4gen

end subroutine

subroutine GetLambdaBSM(Lambda_BSM,Lambda2_BSM)
   use ModParameters
   implicit none
   double precision, intent(out) :: Lambda_BSM,Lambda2_BSM

   Lambda_BSM = Lambda/GeV
   Lambda2_BSM = Lambda2/GeV
end subroutine

subroutine GetSpinZeroVVCouplings(NReso, useWWcoupl, vvcoupl, cqsq, Lambda_qsq, Lambdag, Lambdag_zgs1, Lambdag_Q)
   use ModMisc
   use ModParameters
   implicit none
   integer, intent(in) :: NReso
   complex(8), intent(out) :: vvcoupl(SIZE_HVV)
   integer, intent(out) :: cqsq(SIZE_HVV_CQSQ)
   double precision, intent(out) :: Lambda_qsq(1:SIZE_HVV_LAMBDAQSQ,1:SIZE_HVV_CQSQ)
   double precision, intent(out) :: Lambdag(1:SIZE_HVV_LAMBDAQSQ),Lambdag_zgs1,Lambdag_Q
   logical, intent(in) :: useWWcoupl

   vvcoupl(:)=0d0
   cqsq(:)=0d0
   Lambda_qsq(:,:)=0d0
   Lambdag(:)=0d0


   if (NReso.eq.1) then! first (Higgs) resonance
      Lambdag_zgs1 = Lambda_zgs1
      Lambdag_Q = Lambda_Q
      if(.not.useWWcoupl) then
         Lambdag(LambdaHIGGS_QSQ_VV_1) = Lambda_z1
         Lambdag(LambdaHIGGS_QSQ_VV_2) = Lambda_z2
         Lambdag(LambdaHIGGS_QSQ_VV_3) = Lambda_z3
         Lambdag(LambdaHIGGS_QSQ_VV_4) = Lambda_z4

         cqsq(cLambdaHIGGS_VV_QSQ1) = cz_q1sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1) = Lambda_z11
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1) = Lambda_z21
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1) = Lambda_z31
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1) = Lambda_z41
         cqsq(cLambdaHIGGS_VV_QSQ2) = cz_q2sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2) = Lambda_z12
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2) = Lambda_z22
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2) = Lambda_z32
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2) = Lambda_z42
         cqsq(cLambdaHIGGS_VV_QSQ12) = cz_q12sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12) = Lambda_z10
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12) = Lambda_z20
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12) = Lambda_z30
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12) = Lambda_z40

         vvcoupl(gHIGGS_VV_1) = ghz1
         vvcoupl(gHIGGS_VV_2) = ghz2
         vvcoupl(gHIGGS_VV_3) = ghz3
         vvcoupl(gHIGGS_VV_4) = ghz4

         vvcoupl(gHIGGS_VV_1_PRIME) = ghz1_prime
         vvcoupl(gHIGGS_VV_1_PRIME2) = ghz1_prime2
         vvcoupl(gHIGGS_VV_1_PRIME3) = ghz1_prime3
         vvcoupl(gHIGGS_VV_1_PRIME4) = ghz1_prime4
         vvcoupl(gHIGGS_VV_1_PRIME5) = ghz1_prime5
         vvcoupl(gHIGGS_VV_1_PRIME6) = ghz1_prime6
         vvcoupl(gHIGGS_VV_1_PRIME7) = ghz1_prime7

         vvcoupl(gHIGGS_VV_2_PRIME) = ghz2_prime
         vvcoupl(gHIGGS_VV_2_PRIME2) = ghz2_prime2
         vvcoupl(gHIGGS_VV_2_PRIME3) = ghz2_prime3
         vvcoupl(gHIGGS_VV_2_PRIME4) = ghz2_prime4
         vvcoupl(gHIGGS_VV_2_PRIME5) = ghz2_prime5
         vvcoupl(gHIGGS_VV_2_PRIME6) = ghz2_prime6
         vvcoupl(gHIGGS_VV_2_PRIME7) = ghz2_prime7

         vvcoupl(gHIGGS_VV_3_PRIME) = ghz3_prime
         vvcoupl(gHIGGS_VV_3_PRIME2) = ghz3_prime2
         vvcoupl(gHIGGS_VV_3_PRIME3) = ghz3_prime3
         vvcoupl(gHIGGS_VV_3_PRIME4) = ghz3_prime4
         vvcoupl(gHIGGS_VV_3_PRIME5) = ghz3_prime5
         vvcoupl(gHIGGS_VV_3_PRIME6) = ghz3_prime6
         vvcoupl(gHIGGS_VV_3_PRIME7) = ghz3_prime7

         vvcoupl(gHIGGS_VV_4_PRIME) = ghz4_prime
         vvcoupl(gHIGGS_VV_4_PRIME2) = ghz4_prime2
         vvcoupl(gHIGGS_VV_4_PRIME3) = ghz4_prime3
         vvcoupl(gHIGGS_VV_4_PRIME4) = ghz4_prime4
         vvcoupl(gHIGGS_VV_4_PRIME5) = ghz4_prime5
         vvcoupl(gHIGGS_VV_4_PRIME6) = ghz4_prime6
         vvcoupl(gHIGGS_VV_4_PRIME7) = ghz4_prime7

         vvcoupl(gHIGGS_ZA_2) = ghzgs2
         vvcoupl(gHIGGS_ZA_3) = ghzgs3
         vvcoupl(gHIGGS_ZA_4) = ghzgs4
         vvcoupl(gHIGGS_ZA_1_PRIME2) = ghzgs1_prime2

         vvcoupl(gHIGGS_AA_2) = ghgsgs2
         vvcoupl(gHIGGS_AA_3) = ghgsgs3
         vvcoupl(gHIGGS_AA_4) = ghgsgs4

      else
         Lambdag(LambdaHIGGS_QSQ_VV_1) = Lambda_w1
         Lambdag(LambdaHIGGS_QSQ_VV_2) = Lambda_w2
         Lambdag(LambdaHIGGS_QSQ_VV_3) = Lambda_w3
         Lambdag(LambdaHIGGS_QSQ_VV_4) = Lambda_w4

         cqsq(cLambdaHIGGS_VV_QSQ1) = cw_q1sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1) = Lambda_w11
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1) = Lambda_w21
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1) = Lambda_w31
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1) = Lambda_w41
         cqsq(cLambdaHIGGS_VV_QSQ2) = cw_q2sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2) = Lambda_w12
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2) = Lambda_w22
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2) = Lambda_w32
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2) = Lambda_w42
         cqsq(cLambdaHIGGS_VV_QSQ12) = cw_q12sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12) = Lambda_w10
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12) = Lambda_w20
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12) = Lambda_w30
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12) = Lambda_w40

         vvcoupl(gHIGGS_VV_1) = ghw1
         vvcoupl(gHIGGS_VV_2) = ghw2
         vvcoupl(gHIGGS_VV_3) = ghw3
         vvcoupl(gHIGGS_VV_4) = ghw4

         vvcoupl(gHIGGS_VV_1_PRIME) = ghw1_prime
         vvcoupl(gHIGGS_VV_1_PRIME2) = ghw1_prime2
         vvcoupl(gHIGGS_VV_1_PRIME3) = ghw1_prime3
         vvcoupl(gHIGGS_VV_1_PRIME4) = ghw1_prime4
         vvcoupl(gHIGGS_VV_1_PRIME5) = ghw1_prime5
         vvcoupl(gHIGGS_VV_1_PRIME6) = ghw1_prime6
         vvcoupl(gHIGGS_VV_1_PRIME7) = ghw1_prime7

         vvcoupl(gHIGGS_VV_2_PRIME) = ghw2_prime
         vvcoupl(gHIGGS_VV_2_PRIME2) = ghw2_prime2
         vvcoupl(gHIGGS_VV_2_PRIME3) = ghw2_prime3
         vvcoupl(gHIGGS_VV_2_PRIME4) = ghw2_prime4
         vvcoupl(gHIGGS_VV_2_PRIME5) = ghw2_prime5
         vvcoupl(gHIGGS_VV_2_PRIME6) = ghw2_prime6
         vvcoupl(gHIGGS_VV_2_PRIME7) = ghw2_prime7

         vvcoupl(gHIGGS_VV_3_PRIME) = ghw3_prime
         vvcoupl(gHIGGS_VV_3_PRIME2) = ghw3_prime2
         vvcoupl(gHIGGS_VV_3_PRIME3) = ghw3_prime3
         vvcoupl(gHIGGS_VV_3_PRIME4) = ghw3_prime4
         vvcoupl(gHIGGS_VV_3_PRIME5) = ghw3_prime5
         vvcoupl(gHIGGS_VV_3_PRIME6) = ghw3_prime6
         vvcoupl(gHIGGS_VV_3_PRIME7) = ghw3_prime7

         vvcoupl(gHIGGS_VV_4_PRIME) = ghw4_prime
         vvcoupl(gHIGGS_VV_4_PRIME2) = ghw4_prime2
         vvcoupl(gHIGGS_VV_4_PRIME3) = ghw4_prime3
         vvcoupl(gHIGGS_VV_4_PRIME4) = ghw4_prime4
         vvcoupl(gHIGGS_VV_4_PRIME5) = ghw4_prime5
         vvcoupl(gHIGGS_VV_4_PRIME6) = ghw4_prime6
         vvcoupl(gHIGGS_VV_4_PRIME7) = ghw4_prime7

         vvcoupl(gHIGGS_ZA_2) = czero
         vvcoupl(gHIGGS_ZA_3) = czero
         vvcoupl(gHIGGS_ZA_4) = czero
         vvcoupl(gHIGGS_ZA_1_PRIME2) = czero

         vvcoupl(gHIGGS_AA_2) = czero
         vvcoupl(gHIGGS_AA_3) = czero
         vvcoupl(gHIGGS_AA_4) = czero
      endif

   else if (NReso.eq.2) then! second resonance
      Lambdag_zgs1 = Lambda2_zgs1
      Lambdag_Q = Lambda2_Q
      if(.not.useWWcoupl) then
         Lambdag(LambdaHIGGS_QSQ_VV_1) = Lambda2_z1
         Lambdag(LambdaHIGGS_QSQ_VV_2) = Lambda2_z2
         Lambdag(LambdaHIGGS_QSQ_VV_3) = Lambda2_z3
         Lambdag(LambdaHIGGS_QSQ_VV_4) = Lambda2_z4

         cqsq(cLambdaHIGGS_VV_QSQ1) = c2z_q1sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1) = Lambda2_z11
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1) = Lambda2_z21
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1) = Lambda2_z31
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1) = Lambda2_z41
         cqsq(cLambdaHIGGS_VV_QSQ2) = c2z_q2sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2) = Lambda2_z12
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2) = Lambda2_z22
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2) = Lambda2_z32
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2) = Lambda2_z42
         cqsq(cLambdaHIGGS_VV_QSQ12) = c2z_q12sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12) = Lambda2_z10
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12) = Lambda2_z20
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12) = Lambda2_z30
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12) = Lambda2_z40

         vvcoupl(gHIGGS_VV_1) = gh2z1
         vvcoupl(gHIGGS_VV_2) = gh2z2
         vvcoupl(gHIGGS_VV_3) = gh2z3
         vvcoupl(gHIGGS_VV_4) = gh2z4

         vvcoupl(gHIGGS_VV_1_PRIME) = gh2z1_prime
         vvcoupl(gHIGGS_VV_1_PRIME2) = gh2z1_prime2
         vvcoupl(gHIGGS_VV_1_PRIME3) = gh2z1_prime3
         vvcoupl(gHIGGS_VV_1_PRIME4) = gh2z1_prime4
         vvcoupl(gHIGGS_VV_1_PRIME5) = gh2z1_prime5
         vvcoupl(gHIGGS_VV_1_PRIME6) = gh2z1_prime6
         vvcoupl(gHIGGS_VV_1_PRIME7) = gh2z1_prime7

         vvcoupl(gHIGGS_VV_2_PRIME) = gh2z2_prime
         vvcoupl(gHIGGS_VV_2_PRIME2) = gh2z2_prime2
         vvcoupl(gHIGGS_VV_2_PRIME3) = gh2z2_prime3
         vvcoupl(gHIGGS_VV_2_PRIME4) = gh2z2_prime4
         vvcoupl(gHIGGS_VV_2_PRIME5) = gh2z2_prime5
         vvcoupl(gHIGGS_VV_2_PRIME6) = gh2z2_prime6
         vvcoupl(gHIGGS_VV_2_PRIME7) = gh2z2_prime7

         vvcoupl(gHIGGS_VV_3_PRIME) = gh2z3_prime
         vvcoupl(gHIGGS_VV_3_PRIME2) = gh2z3_prime2
         vvcoupl(gHIGGS_VV_3_PRIME3) = gh2z3_prime3
         vvcoupl(gHIGGS_VV_3_PRIME4) = gh2z3_prime4
         vvcoupl(gHIGGS_VV_3_PRIME5) = gh2z3_prime5
         vvcoupl(gHIGGS_VV_3_PRIME6) = gh2z3_prime6
         vvcoupl(gHIGGS_VV_3_PRIME7) = gh2z3_prime7

         vvcoupl(gHIGGS_VV_4_PRIME) = gh2z4_prime
         vvcoupl(gHIGGS_VV_4_PRIME2) = gh2z4_prime2
         vvcoupl(gHIGGS_VV_4_PRIME3) = gh2z4_prime3
         vvcoupl(gHIGGS_VV_4_PRIME4) = gh2z4_prime4
         vvcoupl(gHIGGS_VV_4_PRIME5) = gh2z4_prime5
         vvcoupl(gHIGGS_VV_4_PRIME6) = gh2z4_prime6
         vvcoupl(gHIGGS_VV_4_PRIME7) = gh2z4_prime7

         vvcoupl(gHIGGS_ZA_2) = gh2zgs2
         vvcoupl(gHIGGS_ZA_3) = gh2zgs3
         vvcoupl(gHIGGS_ZA_4) = gh2zgs4
         vvcoupl(gHIGGS_ZA_1_PRIME2) = gh2zgs1_prime2

         vvcoupl(gHIGGS_AA_2) = ghgsgs2
         vvcoupl(gHIGGS_AA_3) = ghgsgs3
         vvcoupl(gHIGGS_AA_4) = ghgsgs4

      else
         Lambdag(LambdaHIGGS_QSQ_VV_1) = Lambda2_w1
         Lambdag(LambdaHIGGS_QSQ_VV_2) = Lambda2_w2
         Lambdag(LambdaHIGGS_QSQ_VV_3) = Lambda2_w3
         Lambdag(LambdaHIGGS_QSQ_VV_4) = Lambda2_w4

         cqsq(cLambdaHIGGS_VV_QSQ1) = c2w_q1sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ1) = Lambda2_w11
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ1) = Lambda2_w21
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ1) = Lambda2_w31
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ1) = Lambda2_w41
         cqsq(cLambdaHIGGS_VV_QSQ2) = c2w_q2sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ2) = Lambda2_w12
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ2) = Lambda2_w22
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ2) = Lambda2_w32
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ2) = Lambda2_w42
         cqsq(cLambdaHIGGS_VV_QSQ12) = c2w_q12sq
         Lambda_qsq(LambdaHIGGS_QSQ_VV_1,cLambdaHIGGS_VV_QSQ12) = Lambda2_w10
         Lambda_qsq(LambdaHIGGS_QSQ_VV_2,cLambdaHIGGS_VV_QSQ12) = Lambda2_w20
         Lambda_qsq(LambdaHIGGS_QSQ_VV_3,cLambdaHIGGS_VV_QSQ12) = Lambda2_w30
         Lambda_qsq(LambdaHIGGS_QSQ_VV_4,cLambdaHIGGS_VV_QSQ12) = Lambda2_w40

         vvcoupl(gHIGGS_VV_1) = gh2w1
         vvcoupl(gHIGGS_VV_2) = gh2w2
         vvcoupl(gHIGGS_VV_3) = gh2w3
         vvcoupl(gHIGGS_VV_4) = gh2w4

         vvcoupl(gHIGGS_VV_1_PRIME) = gh2w1_prime
         vvcoupl(gHIGGS_VV_1_PRIME2) = gh2w1_prime2
         vvcoupl(gHIGGS_VV_1_PRIME3) = gh2w1_prime3
         vvcoupl(gHIGGS_VV_1_PRIME4) = gh2w1_prime4
         vvcoupl(gHIGGS_VV_1_PRIME5) = gh2w1_prime5
         vvcoupl(gHIGGS_VV_1_PRIME6) = gh2w1_prime6
         vvcoupl(gHIGGS_VV_1_PRIME7) = gh2w1_prime7

         vvcoupl(gHIGGS_VV_2_PRIME) = gh2w2_prime
         vvcoupl(gHIGGS_VV_2_PRIME2) = gh2w2_prime2
         vvcoupl(gHIGGS_VV_2_PRIME3) = gh2w2_prime3
         vvcoupl(gHIGGS_VV_2_PRIME4) = gh2w2_prime4
         vvcoupl(gHIGGS_VV_2_PRIME5) = gh2w2_prime5
         vvcoupl(gHIGGS_VV_2_PRIME6) = gh2w2_prime6
         vvcoupl(gHIGGS_VV_2_PRIME7) = gh2w2_prime7

         vvcoupl(gHIGGS_VV_3_PRIME) = gh2w3_prime
         vvcoupl(gHIGGS_VV_3_PRIME2) = gh2w3_prime2
         vvcoupl(gHIGGS_VV_3_PRIME3) = gh2w3_prime3
         vvcoupl(gHIGGS_VV_3_PRIME4) = gh2w3_prime4
         vvcoupl(gHIGGS_VV_3_PRIME5) = gh2w3_prime5
         vvcoupl(gHIGGS_VV_3_PRIME6) = gh2w3_prime6
         vvcoupl(gHIGGS_VV_3_PRIME7) = gh2w3_prime7

         vvcoupl(gHIGGS_VV_4_PRIME) = gh2w4_prime
         vvcoupl(gHIGGS_VV_4_PRIME2) = gh2w4_prime2
         vvcoupl(gHIGGS_VV_4_PRIME3) = gh2w4_prime3
         vvcoupl(gHIGGS_VV_4_PRIME4) = gh2w4_prime4
         vvcoupl(gHIGGS_VV_4_PRIME5) = gh2w4_prime5
         vvcoupl(gHIGGS_VV_4_PRIME6) = gh2w4_prime6
         vvcoupl(gHIGGS_VV_4_PRIME7) = gh2w4_prime7

         vvcoupl(gHIGGS_ZA_2) = czero
         vvcoupl(gHIGGS_ZA_3) = czero
         vvcoupl(gHIGGS_ZA_4) = czero
         vvcoupl(gHIGGS_ZA_1_PRIME2) = czero

         vvcoupl(gHIGGS_AA_2) = czero
         vvcoupl(gHIGGS_AA_3) = czero
         vvcoupl(gHIGGS_AA_4) = czero
      endif
   else
      call error("Resonance not implemented")
   endif! end second resonance

   ! Scale lambdas by 1/GeV for MCFM units rather than JHUGen
   Lambda_qsq(:,:)=Lambda_qsq(:,:)/GeV
   Lambdag(:)=Lambdag(:)/GeV
   Lambdag_zgs1 = Lambdag_zgs1/GeV
   Lambdag_Q = Lambdag_Q/GeV

end subroutine
subroutine GetDistinguishWWCouplingsFlag(doAllow)
   use ModParameters
   implicit none
   integer, intent(out) :: doAllow

   if(distinguish_HWWcouplings) then
      doAllow=1
   else
      doAllow=0
   endif
end subroutine


subroutine GetSpinZeroGGCouplings(NReso, ggcoupl, ggcoupl_4gen)
   use ModMisc
   use ModParameters
   implicit none
   integer, intent(in) :: NReso
   double complex, intent(out) :: ggcoupl(1:3),ggcoupl_4gen(1:3)

   if (NReso.eq.1) then
      ggcoupl(gHIGGS_GG_2) = dcmplx(ghg2)
      ggcoupl(gHIGGS_GG_3) = dcmplx(ghg3)
      ggcoupl(gHIGGS_GG_4) = dcmplx(ghg4)

      ggcoupl_4gen(gHIGGS_GG_2) = dcmplx(ghg2_4gen)
      ggcoupl_4gen(gHIGGS_GG_3) = dcmplx(ghg3_4gen)
      ggcoupl_4gen(gHIGGS_GG_4) = dcmplx(ghg4_4gen)
   else if (NReso.eq.2) then
      ggcoupl(gHIGGS_GG_2) = dcmplx(gh2g2)
      ggcoupl(gHIGGS_GG_3) = dcmplx(gh2g3)
      ggcoupl(gHIGGS_GG_4) = dcmplx(gh2g4)

      ggcoupl_4gen(gHIGGS_GG_2) = dcmplx(gh2g2_4gen)
      ggcoupl_4gen(gHIGGS_GG_3) = dcmplx(gh2g3_4gen)
      ggcoupl_4gen(gHIGGS_GG_4) = dcmplx(gh2g4_4gen)
   else
      call error("Resonance not implemented")
   endif

end subroutine
subroutine GetSpinZeroQQCouplings(NReso, quark_id, qqcoupl, qqcoupl_4gen)
   use ModMisc
   use ModParameters
   implicit none
   integer, intent(in) :: NReso,quark_id
   double complex, intent(out) :: qqcoupl(1:2),qqcoupl_4gen(1:2)

   if (NReso.eq.1) then
      if (quark_id .eq. 6) then
         qqcoupl(gHIGGS_KAPPA) = dcmplx(kappa_top)
         qqcoupl(gHIGGS_KAPPA_TILDE) = dcmplx(kappa_tilde_top)
         qqcoupl_4gen(gHIGGS_KAPPA) = dcmplx(kappa_4gen_top)
         qqcoupl_4gen(gHIGGS_KAPPA_TILDE) = dcmplx(kappa_tilde_4gen_top)
      else if (quark_id .eq. 5) then
         qqcoupl(gHIGGS_KAPPA) = dcmplx(kappa_bot)
         qqcoupl(gHIGGS_KAPPA_TILDE) = dcmplx(kappa_tilde_bot)
         qqcoupl_4gen(gHIGGS_KAPPA) = dcmplx(kappa_4gen_bot)
         qqcoupl_4gen(gHIGGS_KAPPA_TILDE) = dcmplx(kappa_tilde_4gen_bot)
      endif
   else if (NReso.eq.2) then
      if (quark_id .eq. 6) then
         qqcoupl(gHIGGS_KAPPA) = dcmplx(kappa2_top)
         qqcoupl(gHIGGS_KAPPA_TILDE) = dcmplx(kappa2_tilde_top)
         qqcoupl_4gen(gHIGGS_KAPPA) = dcmplx(kappa2_4gen_top)
         qqcoupl_4gen(gHIGGS_KAPPA_TILDE) = dcmplx(kappa2_tilde_4gen_top)
      else if (quark_id .eq. 5) then
         qqcoupl(gHIGGS_KAPPA) = dcmplx(kappa2_bot)
         qqcoupl(gHIGGS_KAPPA_TILDE) = dcmplx(kappa2_tilde_bot)
         qqcoupl_4gen(gHIGGS_KAPPA) = dcmplx(kappa2_4gen_bot)
         qqcoupl_4gen(gHIGGS_KAPPA_TILDE) = dcmplx(kappa2_tilde_4gen_bot)
      endif
   else
      call error("Resonance not implemented")
   endif


end subroutine

subroutine GetATQGCCouplings(coupl)
   use ModParameters
   implicit none
   double complex, intent(out) :: coupl(1:SIZE_ATQGC)

   coupl(gATQGC_dVA) = dV_A
   coupl(gATQGC_dPA) = dP_A
   coupl(gATQGC_dMA) = dM_A

   coupl(gATQGC_dVZ) = dV_Z
   coupl(gATQGC_dPZ) = dP_Z
   coupl(gATQGC_dMZ) = dM_Z

   coupl(gATQGC_dAAWpWm) = dAAWpWm
   coupl(gATQGC_dZAWpWm) = dZAWpWm
   coupl(gATQGC_dZZWpWm) = dZZWpWm

   coupl(gATQGC_dFourA) = dFour_A
   coupl(gATQGC_dFourZ) = dFour_Z
   coupl(gAlpha_SMEW) = (1d0,0d0)
   coupl(gCW) = (0d0,0d0)
end subroutine

subroutine GetEWInputs(Gf_inp_in,aemmz_inp_in,xw_inp_in,wmass_inp_in,zmass_inp_in)
   use ModParameters
   implicit none
   double precision, intent(out) :: Gf_inp_in,aemmz_inp_in,xw_inp_in,wmass_inp_in,zmass_inp_in
   Gf_inp_in=Gf*GeV**2
   aemmz_inp_in=alpha_QED
   xw_inp_in=xw
   wmass_inp_in=M_W/GeV
   zmass_inp_in=M_Z/GeV
end subroutine

subroutine GetQCDCouplings(as_inp,asmz_inp)
   use ModParameters
   implicit none
   double precision, intent(out) :: as_inp,asmz_inp
   as_inp=alphas
   asmz_inp=alphas_mz
end subroutine




! Setup functions for specific MCFM processes

! qqZZqq/qqWWqq/qqVVqq (or _strong versions)
subroutine Setup_MCFM_qqVVqq_firsttime(iProc, dmode1, dmode2)
use ModMisc, only : Error
implicit none
integer, intent(in) :: iProc, dmode1, dmode2
integer npart
common/npart/npart
integer nwz
common/nwz/nwz
integer ndim,ncall,itmx,nprn
double precision xl(mxdim),xu(mxdim),acc
common/bveg1/xl,xu,acc,ndim,ncall,itmx,nprn
integer nqcdjets,nqcdstart
common/nqcdjets/nqcdjets,nqcdstart
integer n2,n3
double precision mass2,width2,mass3,width3
common/breit/n2,n3,mass2,width2,mass3,width3
logical interference,bw34_56
common/interference/interference,bw34_56
double precision vsymfact
common/vsymfact/vsymfact
double precision &
md, mu, ms, mc, mb, mt, &
mel, mmu, mtau, &
hmass, hwidth, &
h2mass, h2width, &
wmass, wwidth, &
zmass, zwidth, &
twidth, &
tauwidth, &
mtausq, mcsq, mbsq
common/masses/ &
md, mu, ms, mc, mb, mt, &
mel, mmu, mtau, &
hmass, hwidth, &
wmass, wwidth, &
zmass, zwidth, &
twidth, &
tauwidth, &
mtausq, mcsq, mbsq

   if (iProc.eq.66 .or. iProc.eq.70) then ! Signal-only
      MCFM_runstring="wbfHO"
   else if (iProc.eq.67 .or. iProc.eq.71) then ! Bkg-only
      MCFM_runstring="wbfBO"
   else if (iProc.eq.68 .or. iProc.eq.72) then  ! Signal+bkg
      MCFM_runstring="wbfALL" ! Doesn't matter what it is
   else if (iProc.eq.69) then  ! QCD bkg.
      MCFM_runstring="sbfBO" ! Doesn't matter what it is
   else
      call Error("Setup_MCFM_qqVVqq_firsttime: Process undefined")
   endif

   npart=6
   nwz=2
   call ckmfill(nwz)
   ndim=16
   nqcdjets=2
   n2=1
   n3=1
   if(abs(dmode1).eq.23) then
      mass2 =zmass
      width2=zwidth
   else if (abs(dmode1).eq.24) then
      mass2 =wmass
      width2=wwidth
   endif
   if(abs(dmode2).eq.23) then
      mass3 =zmass
      width3=zwidth
   else if (abs(dmode2).eq.24) then
      mass3 =wmass
      width3=wwidth
   endif

   ! These two flags are to be changed depending on the 4f flavor
   vsymfact=1d0
   interference=.false.

end subroutine

! gg4f
subroutine Setup_MCFM_gg4f_firsttime(iProc, dmode1, dmode2)
use ModMisc, only : Error
implicit none
integer, intent(in) :: iProc, dmode1, dmode2
integer nuflav
common/nuflav/nuflav
integer npart
common/npart/npart
integer nwz
common/nwz/nwz
integer ndim,ncall,itmx,nprn
double precision xl(mxdim),xu(mxdim),acc
common/bveg1/xl,xu,acc,ndim,ncall,itmx,nprn
integer nqcdjets,nqcdstart
common/nqcdjets/nqcdjets,nqcdstart
integer n2,n3
double precision mass2,width2,mass3,width3
common/breit/n2,n3,mass2,width2,mass3,width3
logical interference,bw34_56
common/interference/interference,bw34_56
double precision vsymfact
common/vsymfact/vsymfact
double precision &
md, mu, ms, mc, mb, mt, &
mel, mmu, mtau, &
hmass, hwidth, &
h2mass, h2width, &
wmass, wwidth, &
zmass, zwidth, &
twidth, &
tauwidth, &
mtausq, mcsq, mbsq
common/masses/ &
md, mu, ms, mc, mb, mt, &
mel, mmu, mtau, &
hmass, hwidth, &
wmass, wwidth, &
zmass, zwidth, &
twidth, &
tauwidth, &
mtausq, mcsq, mbsq

   if (iProc.eq.73) then ! Signal-only
      MCFM_runstring="ggHO"
   else if (iProc.eq.74) then ! Bkg-only
      MCFM_runstring="ggBO"
   else if (iProc.eq.75) then  ! Signal+bkg
      MCFM_runstring="ggALL" ! Doesn't matter what it is
   else
      call Error("Setup_MCFM_gg4f_firsttime: Process undefined")
   endif

   nuflav=1
   npart=4
   nwz=0
   call ckmfill(nwz)
   ndim=10
   nqcdjets=0
   n2=1
   n3=1
   if(abs(dmode1).eq.23) then
      mass2 =zmass
      width2=zwidth
   else if (abs(dmode1).eq.24) then
      mass2 =wmass
      width2=wwidth
   endif
   if(abs(dmode2).eq.23) then
      mass3 =zmass
      width3=zwidth
   else if (abs(dmode2).eq.24) then
      mass3 =wmass
      width3=wwidth
   endif

   ! These two flags are to be changed depending on the 4f flavor
   vsymfact=1d0
   interference=.false.

end subroutine





function Setup_MCFM_qqVVqq(pid_MCFM_in,p_MCFM_in,pid_MCFM,p_MCFM,ZWcode)
use ModParameters, only : Z0_, includeInterference
implicit none
logical :: Setup_MCFM_qqVVqq
integer, intent(in) :: pid_MCFM_in(1:mxpart)
real(8), intent(in) :: p_MCFM_in(1:mxpart,1:4)
integer, intent(out) :: pid_MCFM(1:mxpart),ZWcode
real(8), intent(out) :: p_MCFM(1:mxpart,1:4)
integer :: decayOrdering(1:4),idV(1:2),idVswap(1:2)
integer :: apartOrdering(1:2)
integer :: ip

double precision as_inp, asmz_inp

logical interference,bw34_56
common/interference/interference,bw34_56
double precision vsymfact
common/vsymfact/vsymfact

double precision l(nf),r(nf),le,ln,re,rn,sin2w,q1,l1,r1,q2,l2,r2
common/zcouple/l,r,q1,l1,r1,q2,l2,r2,le,ln,re,rn,sin2w

   Setup_MCFM_qqVVqq=.false.

   call GetQCDCouplings(as_inp,asmz_inp)
   call Set_MCFMQCDCoupl_QCDCouplings(as_inp,asmz_inp)

   pid_MCFM(:) = pid_MCFM_in(:)
   p_MCFM(:,:) = p_MCFM_in(:,:)

   ! Assign ordered daughter momenta
   call Check_DaughterOrdering_MCFM_qqVVqq(pid_MCFM_in(3:6),decayOrdering,idV,idVswap,ZWcode)
   if (any(decayOrdering .lt. 0)) then
      write(6,*) "Decay ordering could not be determined:",decayOrdering
      return
   endif
   do ip=0,3
      p_MCFM(3+ip,:) = p_MCFM_in(3+decayOrdering(ip+1),:)
      pid_MCFM(3+ip) = pid_MCFM_in(3+decayOrdering(ip+1))
   enddo

   ! Assign ordered associated particle momenta
   call Check_APartHash_MCFM_qqVVqq( &
      (/ pid_MCFM_in(1),pid_MCFM_in(2),pid_MCFM_in(7),pid_MCFM_in(8) /), &
      apartOrdering)
   if (apartOrdering(1).eq.-1 .or. apartOrdering(2).eq.-1) then
      write(6,*) "Associated particle ordering could not be determined:",apartOrdering
      return
   else
      do ip=0,1
         p_MCFM(7+ip,:) = p_MCFM_in(7+apartOrdering(ip+1),:)
         pid_MCFM(7+ip) = pid_MCFM_in(7+apartOrdering(ip+1))
      enddo
   endif

   ! Turn 4f interference on as needed
   if( includeInterference .and. idV(1).eq.idV(2) .and. idVswap(1).eq.idVswap(2) .and. idVswap(1).eq.idV(1) .and. idV(1).eq.Z0_ ) then
      vsymfact=0.5d0
      interference=.true.
   else
      vsymfact=1d0
      interference=.false.
   endif

   ! Set l1, l2
   l1=0d0;r1=0d0;q1=0d0
   l2=0d0;r2=0d0;q2=0d0
   if (pid_MCFM(3).eq.-pid_MCFM(4)) then
      call Set_MCFMCommon_DecayZCouple_Wrapper(pid_MCFM(3),1)
   endif
   if (pid_MCFM(5).eq.-pid_MCFM(6)) then
      call Set_MCFMCommon_DecayZCouple_Wrapper(pid_MCFM(5),2)
   endif
   Setup_MCFM_qqVVqq = .true.

end function

function Setup_MCFM_gg4f(pid_MCFM_in,p_MCFM_in,pid_MCFM,p_MCFM,ZWcode)
use ModParameters, only : Z0_, includeInterference
implicit none
logical :: Setup_MCFM_gg4f
integer, intent(in) :: pid_MCFM_in(1:mxpart)
real(8), intent(in) :: p_MCFM_in(1:mxpart,1:4)
integer, intent(out) :: pid_MCFM(1:mxpart),ZWcode
real(8), intent(out) :: p_MCFM(1:mxpart,1:4)
integer :: decayOrdering(1:4),idV(1:2),idVswap(1:2)
integer :: ip

double precision as_inp, asmz_inp

logical interference,bw34_56
common/interference/interference,bw34_56
double precision vsymfact
common/vsymfact/vsymfact

double precision l(nf),r(nf),le,ln,re,rn,sin2w,q1,l1,r1,q2,l2,r2
common/zcouple/l,r,q1,l1,r1,q2,l2,r2,le,ln,re,rn,sin2w

   Setup_MCFM_gg4f=.false.

      call GetQCDCouplings(as_inp,asmz_inp)
   call Set_MCFMQCDCoupl_QCDCouplings(as_inp,asmz_inp)

   pid_MCFM(:) = pid_MCFM_in(:)
   p_MCFM(:,:) = p_MCFM_in(:,:)

   ! Assign ordered daughter momenta
   call Check_DaughterOrdering_MCFM_gg4f(pid_MCFM_in(3:6),decayOrdering,idV,idVswap,ZWcode)
   if (any(decayOrdering .lt. 0)) then
      write(6,*) "Decay ordering could not be determined:",decayOrdering
      return
   endif
   do ip=0,3
      p_MCFM(3+ip,:) = p_MCFM_in(3+decayOrdering(ip+1),:)
      pid_MCFM(3+ip) = pid_MCFM_in(3+decayOrdering(ip+1))
   enddo

   ! Turn 4f interference on as needed
   if( includeInterference .and. idV(1).eq.idV(2) .and. idVswap(1).eq.idVswap(2) .and. idVswap(1).eq.idV(1) .and. idV(1).eq.Z0_ ) then
      vsymfact=0.5d0
      interference=.true.
   else
      vsymfact=1d0
      interference=.false.
   endif

   ! Set l1, l2
   l1=0d0;r1=0d0;q1=0d0
   l2=0d0;r2=0d0;q2=0d0
   if (pid_MCFM(3).eq.-pid_MCFM(4)) then
      call Set_MCFMCommon_DecayZCouple_Wrapper(pid_MCFM(3),1)
   endif
   if (pid_MCFM(5).eq.-pid_MCFM(6)) then
      call Set_MCFMCommon_DecayZCouple_Wrapper(pid_MCFM(5),2)
   endif
   Setup_MCFM_gg4f = .true.

end function


! Subroutines to check and pass the ordering for the decay particles in the "main" system (e.g. H->4f decay)
subroutine Check_DaughterOrdering_MCFM_qqVVqq(idPart,order,idV,idVswap,ZWcode)
use ModParameters, only : includeInterference, Z0_, Wp_, Wm_, Top_, Not_a_particle_, CoupledVertex, IsALepton, IsDownTypeQuark, IsANeutrino, IsUpTypeQuark, convertLHE
use ModMisc
implicit none
integer, intent(in) :: idPart(1:4)
integer, intent(out) :: order(1:4),idV(1:2),idVswap(1:2),ZWcode
integer :: ip
logical :: isZZ, isWW
integer, parameter :: doZZ=1,doWW=2,doZZorWW=3

character*30 runstring
common/runstring/runstring

   order(:)=(/ 0,1,2,3 /)
   idV(:)=0
   idVswap(:)=Not_a_particle_

   do ip=1,4
      if(abs(idPart(ip)) .eq. abs(Top_)) then
         order(:)=-1
         exit
      endif
   enddo
   if( idPart(1).ne.0 .and. idPart(2).ne.0) then
      idV(1)=CoupledVertex(idPart(1:2),-1)
   endif
   if( idPart(3).ne.0 .and. idPart(4).ne.0) then
      idV(2)=CoupledVertex(idPart(3:4),-1)
   endif
   isZZ = (idV(1).eq.Z0_ .or. idV(1).eq.0) .and. (idV(2).eq.Z0_ .or. idV(2).eq.0)
   isWW = (abs(idV(1)).eq.abs(Wp_) .or. idV(1).eq.0) .and. (abs(idV(2)).eq.abs(Wp_) .or. idV(2).eq.0)

   ! Swap 1-2 or 3-4 if their ordering is antiparticle-particle initially.
   if (convertLHE(idPart(1)).lt.0 .and. convertLHE(idPart(2)).gt.0) then
      call swap(order(1),order(2))
   endif
   if (convertLHE(idPart(3)).lt.0 .and. convertLHE(idPart(4)).gt.0) then
      call swap(order(3),order(4))
   endif

   if ( &
   isZZ .and. (&
   IsALepton(idPart(1)) .or. &
   IsDownTypeQuark(idPart(1)) .or. &
   IsANeutrino(idPart(3)) .or. &
   IsUpTypeQuark(idPart(3)) &
   )  .or. &
   isWW .and. (&
   idV(1).eq.Wm_ .and. idV(2).eq.Wp_ &
   ) &
   ) then
      call swap(order(1),order(3))
      call swap(order(2),order(4))
      call swap(idV(1),idV(2))
   endif

   if(includeInterference) then
      idVswap(:)=0
      if( idPart(2).ne.0 .and. idPart(3).ne.0) then
         idVswap(1)=CoupledVertex((/idPart(3),idPart(2)/),-1)
      endif
      if( idPart(1).ne.0 .and. idPart(4).ne.0) then
         idVswap(2)=CoupledVertex((/idPart(1),idPart(4)/),-1)
      endif
   endif
   if (isWW) then
      call swap(order(1),order(3))
      if(any(idVswap.eq.0) .or. any(idVswap.eq.Not_a_particle_)) then
         runstring = trim(MCFM_runstring) // '_ww'
         ZWcode=doWW
      else ! ZZ combination allowed
         runstring = trim(MCFM_runstring)
         ZWcode=doZZorWW
      endif
   else
      if(any(idVswap.eq.0) .or. any(idVswap.eq.Not_a_particle_) .or. all(idVswap.eq.Z0_)) then
         runstring = trim(MCFM_runstring) // '_zz'
         ZWcode=doZZ
      else
         runstring = trim(MCFM_runstring)
         ZWcode=doZZorWW
      endif
   endif
end subroutine

subroutine Check_DaughterOrdering_MCFM_gg4f(idPart,order,idV,idVswap,ZWcode)
implicit none
integer, intent(in) :: idPart(1:4)
integer, intent(out) :: order(1:4),idV(1:2),idVswap(1:2),ZWcode
   ! Daughter ordering does not change wrt. qqVVqq
   call Check_DaughterOrdering_MCFM_qqVVqq(idPart,order,idV,idVswap,ZWcode)
end subroutine

! Subroutines to check and pass the ordering for the associated particles
! Needs to be an exact translation of MELA/TMCFMUtils::AssociatedParticleOrdering_QQVVQQAny
subroutine Check_APartHash_MCFM_qqVVqq(idAPart,order) ! idAPart is in JHU convention
use ModParameters
use ModHashCollection
implicit none
integer, intent(in) :: idAPart(1:4)
integer, intent(out) :: order(1:2) ! Final state ordering; initial state remains the same
integer :: hashSize
integer, pointer :: hash(:,:)
integer :: ih
logical  :: outFound

   if (Process.eq.69) then
     hashSize = Hash_MCFM_qqVVqqStrong_Size
     hash => Hash_MCFM_qqVVqqStrong
   else
     hashSize = Hash_MCFM_qqVVqq_Size
     hash => Hash_MCFM_qqVVqq
   endif

   outFound=.false.
   order(:)=-1

   do ih=1,hashSize
      if ( &
      .not.( &
      (idAPart(1).eq.0 .or. idAPart(1).eq.hash(ih,1)) &
      .and. &
      (idAPart(2).eq.0 .or. idAPart(2).eq.hash(ih,2)) &
      ) &
      ) cycle

      ! Final particles are q
      if ((IsAJet(idAPart(3)) .or. idAPart(3).eq.0) .and. (IsAJet(idAPart(4)) .or. idAPart(4).eq.0)) then
         if ( &
         (idAPart(3).eq.0 .or. idAPart(3).eq.hash(ih,3)) &
         .and. &
         (idAPart(4).eq.0 .or. idAPart(4).eq.hash(ih,4)) &
         ) then
            order(1)=0
            order(2)=1
            outFound=.true.
         else if ( &
         (idAPart(3).eq.0 .or. idAPart(3).eq.hash(ih,4)) &
         .and. &
         (idAPart(4).eq.0 .or. idAPart(4).eq.hash(ih,3)) &
         ) then
            order(1)=1
            order(2)=0
            outFound=.true.
         endif
      ! Final particles l/nu
      else if ((IsALepton(idAPart(3)) .or. IsANeutrino(idAPart(3))) .and. (IsALepton(idAPart(4)) .or. IsANeutrino(idAPart(4)))) then
         if ( &
            abs(hash(ih,1)).eq.abs(hash(ih,2)) .and. &
            abs(hash(ih,1)).eq.abs(hash(ih,3)) .and. &
            abs(hash(ih,1)).eq.abs(hash(ih,4))       &
            ) cycle ! Do not consider the ordering in uquq_uquq or dqdq_dqdq

         !write(6,*) "Comparing has element",hash(ih,:),"to associated particles",idAPart(3),idAPart(4)
         !write(6,*) "sign(1, convertLHE(idAPart(3)))=",sign(1, convertLHE(idAPart(3))),"?=",sign(1, convertLHE(hash(ih,3)))
         !write(6,*) "sign(1, convertLHE(idAPart(4)))=",sign(1, convertLHE(idAPart(4))),"?=",sign(1, convertLHE(hash(ih,4)))
         !write(6,*) "IsALepton(idAPart(3))=",IsALepton(idAPart(3)),"?=IsDownTypeQuark(hash(ih,3)))=",IsDownTypeQuark(hash(ih,3))
         !write(6,*) "IsANeutrino(idAPart(3))=",IsANeutrino(idAPart(3)),"?=IsUpTypeQuark(hash(ih,3)))=",IsUpTypeQuark(hash(ih,3))
         !write(6,*) "IsALepton(idAPart(4))=",IsALepton(idAPart(4)),"?=IsDownTypeQuark(hash(ih,4)))=",IsDownTypeQuark(hash(ih,4))
         !write(6,*) "IsANeutrino(idAPart(4))=",IsANeutrino(idAPart(4)),"?=IsUpTypeQuark(hash(ih,4)))=",IsUpTypeQuark(hash(ih,4))

         if ( &
         ( &
         sign(1, convertLHE(idAPart(3))).eq.sign(1, convertLHE(hash(ih,3))) .and. &
         ((IsALepton(idAPart(3)) .and. IsDownTypeQuark(hash(ih,3))) .or. (IsANeutrino(idAPart(3)) .and. IsUpTypeQuark(hash(ih,3)))) &
         ) &
         .and. &
         ( &
         sign(1, convertLHE(idAPart(4))).eq.sign(1, convertLHE(hash(ih,4))) .and. &
         ((IsALepton(idAPart(4)) .and. IsDownTypeQuark(hash(ih,4))) .or. (IsANeutrino(idAPart(4)) .and. IsUpTypeQuark(hash(ih,4)))) &
         ) &
         ) then
            order(1)=0
            order(2)=1
            outFound=.true.
         else if ( &
         ( &
         sign(1, convertLHE(idAPart(3))).eq.sign(1, convertLHE(hash(ih,4))) .and. &
         ((IsALepton(idAPart(3)) .and. IsDownTypeQuark(hash(ih,4))) .or. (IsANeutrino(idAPart(3)) .and. IsUpTypeQuark(hash(ih,4)))) &
         ) &
         .and. &
         ( &
         sign(1, convertLHE(idAPart(4))).eq.sign(1, convertLHE(hash(ih,3))) .and. &
         ((IsALepton(idAPart(4)) .and. IsDownTypeQuark(hash(ih,3))) .or. (IsANeutrino(idAPart(4)) .and. IsUpTypeQuark(hash(ih,3)))) &
         ) &
         ) then
            order(1)=1
            order(2)=0
            outFound=.true.
         endif
         if ( CoupledVertex(idAPart(3:4), -1).ne.CoupledVertex(hash(ih,3:4),-1) ) outFound=.false.
      endif
      if (outFound) then
         exit
      endif
   enddo

   !pause

end subroutine

subroutine EvalAmp_qqVVqq(idin, pin, msq)
use ModParameters
use ModMisc
implicit none
integer, intent(in) :: idin(1:mxpart)
real(8), intent(in) :: pin(1:mxpart,1:4)
real(8)             :: pin_MCFMconv(1:mxpart,1:4)
integer :: ZWcode
integer :: id_MCFM(1:mxpart),id_MCFM_78swap(1:mxpart),idDummy(1:mxpart)
real(8) :: p_MCFM(1:mxpart,1:4)
real(8) :: msq(-5:5,-5:5),msq_tmp(-5:5,-5:5)
integer, parameter :: doZZ=1,doWW=2,doZZorWW=3
logical :: doCompute,doNotWipe
integer :: i,j,ip

   msq(:,:)=0d0
   msq_tmp(:,:)=0d0

   pin_MCFMconv(:,:)=pin(:,:)/GeV

   doCompute = Setup_MCFM_qqVVqq(idin,pin_MCFMconv,id_MCFM,p_MCFM,ZWcode)
   if (.not.doCompute) then
      write(6,*) "mod_MCFMWrapper::EvalAmp_qqVVqq: Setup failed for idin:",idin,"(id_MCFM:",id_MCFM,")"
      pause
   endif
   if (doCompute) then
      idDummy=idin
      id_MCFM_78swap=id_MCFM
      call swap(id_MCFM_78swap(7),id_MCFM_78swap(8))

      if(ZWcode.eq.doZZ) then
         if ((Process.ge.66 .and. Process.le.68) .or. (Process.ge.70 .and. Process.le.72)) then
            call SetupParticleLabels(id_MCFM,1,8,.true.,.true.) ! Assign plabels
            call qq_zzqq(p_MCFM,msq)
            if (id_MCFM(7).eq.0 .and. id_MCFM(8).eq.0) then ! Calculate for swapped momentum combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap just the momenta
               call qq_zzqq(p_MCFM,msq_tmp)
               msq = msq + msq_tmp
               do i=-5,5
                  msq(i,i)=msq(i,i)*0.5d0
               enddo
            else if (id_MCFM(7).eq.0 .or. id_MCFM(8).eq.0) then ! Calculate for wrong combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap the momenta
               call SetupParticleLabels(id_MCFM_78swap,7,8,.true.,.true.) ! Assign plabels
               call qq_zzqq(p_MCFM,msq_tmp)
               do i=-5,5
               do j=-5,5
                  if (msq(i,j).eq.0d0) then ! Non-zero MEs in original configuration are the correct ones, just replace 0 MEs
                     msq(i,j)=msq_tmp(i,j)
                  endif
               enddo
               enddo
            endif
         else if (Process.eq.69) then
            call SetupParticleLabels(id_MCFM,1,8,.false.,.true.) ! Assign plabels
            call qq_zzqqstrong(p_MCFM,msq)
            if (id_MCFM(7).eq.0 .and. id_MCFM(8).eq.0) then ! Calculate for swapped momentum combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap just the momenta
               call qq_zzqqstrong(p_MCFM,msq_tmp)
               msq = msq + msq_tmp
               do i=-5,5
                  if (i.eq.0) cycle ! gg->qqb+qbq does not need to be multiplied by 1/2
                  msq(i,i)=msq(i,i)*0.5d0
               enddo
               ! Subtract qqb->gg, which was counted twice
               id_MCFM(7:8)=Glu_
               call SetupParticleLabels(id_MCFM,7,8,.false.,.true.) ! Assign plabels
               id_MCFM(7:8)=0
               call qq_zzqqstrong(p_MCFM,msq_tmp)
               msq = msq - msq_tmp
            else if (id_MCFM(7).eq.0 .or. id_MCFM(8).eq.0) then ! Calculate for wrong combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap the momenta
               call SetupParticleLabels(id_MCFM_78swap,7,8,.false.,.true.) ! Assign plabels
               call qq_zzqqstrong(p_MCFM,msq_tmp)
               do i=-5,5
               do j=-5,5
                  if (msq(i,j).eq.0d0) then ! Non-zero MEs in original configuration are the correct ones, just replace 0 MEs
                     msq(i,j)=msq_tmp(i,j)
                  endif
               enddo
               enddo
            endif
         else
            call Error("EvalAmp_qqVVqq: Process not implemented!")
         endif
      else if(ZWcode.eq.doWW) then
         if ((Process.ge.66 .and. Process.le.68) .or. (Process.ge.70 .and. Process.le.72)) then
            call SetupParticleLabels(id_MCFM,1,8,.true.,.true.) ! Assign plabels
            call qq_wwqq(p_MCFM,msq)
            if (id_MCFM(7).eq.0 .and. id_MCFM(8).eq.0) then ! Calculate for swapped momentum combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap just the momenta
               call qq_wwqq(p_MCFM,msq_tmp)
               msq = msq + msq_tmp
               do i=-5,5
                  msq(i,i)=msq(i,i)*0.5d0
               enddo
            else if (id_MCFM(7).eq.0 .or. id_MCFM(8).eq.0) then ! Calculate for wrong combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap the momenta
               call SetupParticleLabels(id_MCFM_78swap,7,8,.true.,.true.) ! Assign plabels
               call qq_wwqq(p_MCFM,msq_tmp)
               do i=-5,5
               do j=-5,5
                  if (msq(i,j).eq.0d0) then ! Non-zero MEs in original configuration are the correct ones, just replace 0 MEs
                     msq(i,j)=msq_tmp(i,j)
                  endif
               enddo
               enddo
            endif
         else if (Process.eq.69) then
            call SetupParticleLabels(id_MCFM,1,8,.false.,.true.) ! Assign plabels
            call qq_wwqqstrong(p_MCFM,msq)
            if (id_MCFM(7).eq.0 .and. id_MCFM(8).eq.0) then ! Calculate for swapped momentum combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap just the momenta
               call qq_wwqqstrong(p_MCFM,msq_tmp)
               msq = msq + msq_tmp
               do i=-5,5
                  if (i.eq.0) cycle ! gg->qqb+qbq does not need to be multiplied by 1/2
                  msq(i,i)=msq(i,i)*0.5d0
               enddo
               ! Subtract qqb->gg, which was counted twice
               id_MCFM(7:8)=Glu_
               call SetupParticleLabels(id_MCFM,7,8,.false.,.true.) ! Assign plabels
               id_MCFM(7:8)=0
               call qq_wwqqstrong(p_MCFM,msq_tmp)
               msq = msq - msq_tmp
            else if (id_MCFM(7).eq.0 .or. id_MCFM(8).eq.0) then ! Calculate for wrong combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap the momenta
               call SetupParticleLabels(id_MCFM_78swap,7,8,.false.,.true.) ! Assign plabels
               call qq_wwqqstrong(p_MCFM,msq_tmp)
               do i=-5,5
               do j=-5,5
                  if (msq(i,j).eq.0d0) then ! Non-zero MEs in original configuration are the correct ones, just replace 0 MEs
                     msq(i,j)=msq_tmp(i,j)
                  endif
               enddo
               enddo
            endif
         else
            call Error("EvalAmp_qqVVqq: Process not implemented!")
         endif
      else if(ZWcode.eq.doZZorWW) then
         if ((Process.ge.66 .and. Process.le.68) .or. (Process.ge.70 .and. Process.le.72)) then
            call SetupParticleLabels(id_MCFM,1,8,.true.,.true.) ! Assign plabels
            call qq_vvqq(p_MCFM,msq)
            if (id_MCFM(7).eq.0 .and. id_MCFM(8).eq.0) then ! Calculate for swapped momentum combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap just the momenta
               call qq_vvqq(p_MCFM,msq_tmp)
               msq = msq + msq_tmp
               do i=-5,5
                  msq(i,i)=msq(i,i)*0.5d0
               enddo
            else if (id_MCFM(7).eq.0 .or. id_MCFM(8).eq.0) then ! Calculate for wrong combination
               call swap(p_MCFM(7,:),p_MCFM(8,:)) ! Swap the momenta
               call SetupParticleLabels(id_MCFM_78swap,7,8,.true.,.true.) ! Assign plabels
               call qq_vvqq(p_MCFM,msq_tmp)
               do i=-5,5
               do j=-5,5
                  if (msq(i,j).eq.0d0) then ! Non-zero MEs in original configuration are the correct ones, just replace 0 MEs
                     msq(i,j)=msq_tmp(i,j)
                  endif
               enddo
               enddo
            endif
         else
            call Error("EvalAmp_qqVVqq: Process not implemented!")
         endif
      else
         call Error("EvalAmp_qqVVqq: ZWcode not implemented!")
      endif

      ! Wipe the MEs that are not supposed to exist
      do i=-5,5;do j=-5,5
         doNotWipe=.false.
         if ( &
         ( id_MCFM(1).eq.0 .or. id_MCFM(1).eq.convertFromPartIndex(i) ) .and. &
         ( id_MCFM(2).eq.0 .or. id_MCFM(2).eq.convertFromPartIndex(j) ) &
         ) then
            idDummy(1)=convertFromPartIndex(i); idDummy(2)=convertFromPartIndex(j)
            doNotWipe = Setup_MCFM_qqVVqq(idDummy,pin_MCFMconv,id_MCFM_78swap,p_MCFM,ZWcode) ! no longer using the last three arguments
         endif
         if (.not. doNotWipe) then
            msq(i,j)=0d0
         endif
      enddo;enddo

   endif

end subroutine

subroutine EvalAmp_gg4f(idin, pin, msq)
use ModParameters
use ModMisc
implicit none
integer, intent(in) :: idin(1:mxpart)
real(8), intent(in) :: pin(1:mxpart,1:4)
real(8)             :: pin_MCFMconv(1:mxpart,1:4)
integer :: ZWcode
integer :: id_MCFM(1:mxpart)
real(8) :: p_MCFM(1:mxpart,1:4)
real(8) :: msq(-5:5,-5:5),msqgg
integer, parameter :: doZZ=1,doWW=2,doZZorWW=3
logical :: doCompute,doNotWipe
integer :: i,j,ip

   msq(:,:)=0d0
   msqgg=0d0

   pin_MCFMconv(:,:)=pin(:,:)/GeV

   doCompute = Setup_MCFM_gg4f(idin,pin_MCFMconv,id_MCFM,p_MCFM,ZWcode)
   if (doCompute) then

      if(ZWcode.eq.doZZ) then
         if ((Process.ge.73 .and. Process.le.75)) then
            call SetupParticleLabels(id_MCFM,1,6,.false.,.true.) ! Assign plabels
            !do i=1,6
            !   write(6,*) "Particle",i,"id | momentum =",convertLHE(id_MCFM(i))," | ",p_MCFM(i,:)
            !enddo
            if (Process.eq.73) then
               call gg_hzz_tb(p_MCFM,msq)
            else if (Process.eq.74) then
               call gg_zz(p_MCFM,msqgg)
               msq(0,0)=msqgg
            else if (Process.eq.75) then
               call gg_zz_all(p_MCFM,msq)
            else
               call Error("EvalAmp_gg4f: Process not implemented!")
            endif
            !pause
         endif
      else if(ZWcode.eq.doWW .or. ZWcode.eq.doZZorWW) then
         if ((Process.ge.73 .and. Process.le.75)) then
            call SetupParticleLabels(id_MCFM,1,6,.false.,.true.) ! Assign plabels
            !do i=1,6
            !   write(6,*) "Particle",i,"id | momentum =",convertLHE(id_MCFM(i))," | ",p_MCFM(i,:)
            !enddo
            if (Process.eq.73) then
               call gg_hvv_tb(p_MCFM,msq)
            else if (Process.eq.74) then
               call gg_vv(p_MCFM,msqgg)
               msq(0,0)=msqgg
               !call gg_ww(p_MCFM,msqgg)
               !print *,"vv vs ww:",msq(0,0)," | ",msqgg
               !pause
            else if (Process.eq.75) then
               call gg_vv_all(p_MCFM,msq)
            else
               call Error("EvalAmp_gg4f: Process not implemented!")
            endif
            !pause
         endif
      else
         call Error("EvalAmp_gg4f: ZWcode not implemented!")
      endif

      ! Wipe the ME if it is not supposed to exist
      if ( &
      .not.(&
      ( id_MCFM(1).eq.0 .or. id_MCFM(1).eq.convertFromPartIndex(0) ) .and. &
      ( id_MCFM(2).eq.0 .or. id_MCFM(2).eq.convertFromPartIndex(0) ) &
      ) &
      ) then
         msq(0,0)=0d0
      endif

   else
      write(6,*) "mod_MCFMWrapper::EvalAmp_gg4f: Setup failed for idin:",idin,"(id_MCFM:",id_MCFM,")"
      pause
   endif

end subroutine


END MODULE
