module systemdef
      use types
      use ppac_types

implicit none

contains

subroutine check_Calc(CalcParams)
! perform control and feed commons
!implicit double precision (a-h,o-z)
!implicit integer (i-n)
implicit none

type(CalculationBlock) :: CalcParams
integer :: i

write(LOUT,'()')
!write(LOUT,'(1x,a)') 'RUN INPUT CHECK'
!write(LOUT,'(8a10)') ('**********',i=1,8)
!write(LOUT,'()')

!check RDMType
if(CalcParams%RDMType==RDM_TYPE_DMRG) then
   !if(CalcParams%InterfaceType.ne.INTER_TYPE_OWN) then
   !   write(6,'(1x,a)') "ERROR! RDMType DMRG REQUIRES:"
   !   write(6,'(1x,a)') "Interface      OWN"
   !   stop
   !elseif(CalcParams%RDMSource.ne.INTER_TYPE_OWN) then
   !if(CalcParams%RDMSource.ne.INTER_TYPE_OWN) then
   !   write(6,'(1x,a)') "ERROR! RDMType DMRG REQUIRES:"
   !   write(6,'(1x,a)') "RDMSource      OWN"
   !   stop
   !endif

endif

! check JobType
select case(CalcParams%JobType)

! AC
case(1,14,15,16)
  if (CalcParams%DBBSC==2.and.CalcParams%TwoMoInt>1) then
     write(6,'(1x,a)') "AC(n)-CBS[H] with FOFO..."
     !write(6,'(1x,a)') "ERROR! AC(n)-CBS[H] not ready with FOFO!"
     !stop "Error: check_Calc"
   endif

! AC1
case(3)
  if (CalcParams%DBBSC==2.and.CalcPArams%TwoMoInt==1) then
     write(6,'(1x,a)') "ERROR! AC1-CBS[H] not ready with INCORE"
     stop "Error: check_Calc"
   endif

!SAPT
case(5)

   if(CalcParams%InterfaceType.eq.INTER_TYPE_OWN) then
      write(6,'(1x,a)') "ERROR! SAPT REQUIRES:"
      write(6,'(1x,a)') "Interface    DALTON/MOLPRO"
     stop "Error: check_Calc"
   endif

   if(CalcParams%RDMSource.eq.INTER_TYPE_OWN) then
      write(6,'(1x,a)') "ERROR! SAPT REQUIRES:"
      write(6,'(1x,a)') "RDMSource    DALTON/MOLPRO"
      stop "Error: check_Calc"
   endif

! RESPONSE
case(17)
   if (CalcParams%NFreqOm .gt. 10) then
      write(6,'(1x,a)') "ERROR! MORE THAN 10 FREQUENCIES!"
      stop "Error: check_Calc"
   endif

end select

! check interface
select case(CalcParams%InterfaceType)
! Dalton
case(1)
   if(CalcParams%RDMSource==INTER_TYPE_OWN) then
     ! write(LOUT,'(1x,a)') 'ERROR! Dalton INTERFACE REQUIRES:'
     ! write(LOUT,'(1x,a)') 'RDMSource     DALTON'
     ! stop
      write(LOUT,'(1x,a)') 'WARNING! Dalton INTERFACE USED WITH:'
      write(LOUT,'(1x,a)') 'RDMSource     OWN'
   elseif(CalcParams%SymType==TYPE_SYM) then
      write(LOUT,'(1x,a)') 'ERROR! Dalton INTERFACE REQUIRES:'
      write(LOUT,'(1x,a)') 'Symmetry      NOSYM'
      stop
   endif
! Molpro
case(2)
   if(CalcParams%RDMSource.ne.INTER_TYPE_MOL) then
      print*, 'RDMSource',CalcParams%RDMSource,INTER_TYPE_MOL
      write(LOUT,'(1x,a)') 'ERROR! Molpro INTERFACE REQUIRES:'
      write(LOUT,'(1x,a)') 'RDMSource     MOLPRO'
      stop
    elseif(CalcParams%RDMType==RDM_TYPE_GVB.or.&
           CalcParams%RDMType==RDM_TYPE_DMRG) then
      write(LOUT,'(1x,a)') 'ERROR! INTERFACE Molpro REQUIRES :'
      write(LOUT,'(1x,a)') 'RDMType     CAS'
      stop
   endif
end select

!! check Fragments (EERPA)
!if(CalcParams%Fragments==1) then
!  write(6,'(1x,a)') 'EERPA CALCULATIONS REQUESTED'
!  write(LOUT,'()')
!  if(CalcParams%RDMType==RDM_TYPE_CAS.or.&
!     CalcParams%RDMType==RDM_TYPE_DMRG) then
!     write(6,'(1x,a)') 'ERROR! EERPA REQUIRES:'
!     write(6,'(1x,a)') 'RDMType     GVB or APSG'
!     stop
!  endif
!endif

write(LOUT,'(1x,a)') 'INPUT CHECK PASSED'
write(LOUT,'(8a10)') ('**********',i=1,8)


end subroutine check_Calc

subroutine fill_Flags(Input,Flags)
implicit none

type(InputData) :: Input
type(FlagsData) :: Flags
integer :: i
logical :: ph_thc_at

! if block FLAGS present: CALCULATION block ignored
! default AC-GVB flags are overwritten by the user - good luck!
if(Input%iflag==1) then

   Flags = Input%Flags
   write(LOUT,'()')
   write(LOUT,'(1x,a)') 'IMPORTANT! FLAGS BLOCK PRESENT: CALCULATION &
               &BLOCK IGNORED!'
   write(LOUT,'(1x,a)') 'INSTEAD, DEFAULT AC-GVB FLAGS OVERWRITTEN BY &
               &VALUES GIVEN IN FLAGS BLOCK!'
   write(LOUT,'()')
   write(LOUT,'(8a10)') ('**********',i=1,8)

else
  ! set JobType
   Flags%JobType = Input%CalcParams%JobType

  ! set BasisSet
   if( allocated(Input%CalcParams%BasisSet)) then
      Flags%BasisSet = Input%CalcParams%BasisSet
   endif
   if( allocated(Input%CalcParams%BasisSetPath)) then
      Flags%BasisSetPath = Input%CalcParams%BasisSetPath
   endif

  ! set TwoEl type
   Flags%ITwoEl = Input%CalcParams%TwoMoInt

  ! set Cholesky decomposition and THC (tensor hypercontraction)
   Flags%ICholesky     = Input%CholeskyParams%Cholesky
   Flags%ICholeskyBIN  = Input%CholeskyParams%CholeskyBIN
   Flags%ICholeskyOTF  = Input%CholeskyParams%CholeskyOTF
   Flags%ICholeskyTHC  = Input%CholeskyParams%CholeskyTHC
   Flags%ICholeskyAccu = Input%CholeskyParams%CholeskyAccu
   Flags%DCholeskyThr  = Input%CholeskyParams%CholeskyThr
   Flags%DTHCThr       = Input%CholeskyParams%THCThr
   Flags%H0external    = Input%CholeskyParams%H0external
   Flags%ITHCIO        = Input%CholeskyParams%THCIO
   if( allocated(Input%CholeskyParams%THCFile)) then
      Flags%THCFile = Input%CholeskyParams%THCFile
   endif
   
   Flags%IH0Test       = Input%CholeskyParams%H0Test

  ! set DFT grid
   Flags%IGridType = Input%CalcParams%GridType
   if (Input%CalcParams%DeclareGrid) then
      if (Flags%IGridType <= 4) Flags%InternalGrid = 1
   endif

  ! set units
  Flags%IUnits = Input%CalcParams%Units

  ! reduce virtuals
   Flags%IRedVirt = Input%CalcParams%RedVirt

  ! RDM2 settings
   Flags%IRdm2Typ = Input%CalcParams%Rdm2Type

  ! compute orbital relaxation
   Flags%IOrbRelax = Input%CalcParams%OrbRelax

  ! compute orbital relaxation
   Flags%IOrbIncl  = Input%CalcParams%OrbIncl

  ! memory in 2ints sorter (readtwoint) 
   Flags%MemVal   = Input%CalcParams%MemVal
   Flags%MemType  = Input%CalcParams%MemType

  ! Interface
  select case(Input%CalcParams%InterfaceType)
  case(INTER_TYPE_DAL)
     Flags%IDALTON = 1
     Flags%IAO     = 0
     Flags%INO     = 0
     Flags%NoSym   = 1
     Flags%IA = 1
     Flags%ORBITAL_ORDERING = 3 ! ORBITAL_ORDERING_DALTON

  case(INTER_TYPE_MOL)
     Flags%IDALTON = 0
     Flags%IMOLPRO = 1
     Flags%IAO     = 1
     Flags%INO     = 1
     !Flags%NoSym   = Input%CalcParams%SymType
     Flags%IA = 1
     Flags%ORBITAL_ORDERING = 1 ! ORBITAL_ORDERING_MOLPRO

  case(INTER_TYPE_OWN)
     Flags%IDALTON = 0
     Flags%IA = 1

  case(INTER_TYPE_ORCA)
        if (Input%CalcParams%Intformat.ne.INT_FCIDUMP)then    
     Flags%IDALTON = 1
     Flags%ICASSCF = 1
     Flags%IDMRG   = 1
     Flags%iORCA   = 1
     Flags%IAO     = 0
     Flags%INO     = 0
     Flags%NoSym   = 1
     Flags%IA = 1
     Flags%ORBITAL_ORDERING = 2 ! ORBITAL_ORDERING_ORCA
     else
           Flags%IDALTON = 0
           Flags%IORCA = 1
           Flags%ORBITAL_ORDERING = 2
           Flags%Parser = PARSER_AT
     end if

  case(INTER_TYPE_PYSCF)
     Flags%IDALTON = 0
     Flags%IPYSCF  = 1
     Flags%ORBITAL_ORDERING = 5 ! ORBITAL_ORDERING_PYSCF
     Flags%Parser = PARSER_AT
  case(INTER_TYPE_CHRONUSQ)
     Flags%IDALTON = 0
     Flags%ICHRONUSQ  = 1
     Flags%Parser = PARSER_AT

end select

  Flags%InterFaceType = Input%CalcParams%InterfaceType

  if(Input%CalcParams%Restart) Flags%IRes = 1

! RDMType
  Flags%RDMType = Input%CalcParams%RDMType
  select case(Input%CalcParams%RDMType)
  case(RDM_TYPE_GVB)
     Flags%IGVB = 1
     Flags%ISAPSG  = 0
     Flags%ICASSCF = 0

  case(RDM_TYPE_APSG)
     Flags%IGVB    = 0
     Flags%ISAPSG  = 1
     Flags%ICASSCF = 0

  case(RDM_TYPE_CAS)
     FLags%IGVB = 0
     Flags%ICASSCF = 1

  case(RDM_TYPE_DMRG)
     Flags%ICASSCF = 1
     Flags%IDMRG   = 1

  case(RDM_TYPE_HF)
     FLags%IGVB = 0
     Flags%ICASSCF = 1
     Flags%ISHF = 1

  case(RDM_TYPE_UKS)
     Flags%IUKS = 1
     Flags%IUHF = 0
     Flags%IGVB = 0
     Flags%ICASSCF = 1

  case(RDM_TYPE_UHF)
     Flags%IUKS = 0
     Flags%IUHF = 1
     Flags%IGVB = 0
     Flags%ICASSCF = 1

  case(RDM_TYPE_RKS)
        Flags%Parser = PARSER_AT
        Flags%Dispatch = DISPATCH_DD
  case default
     write(LOUT,'(1x,a)') 'RDMType not declared! Assuming ICASSCF=1!'
     FLags%IGVB    = 0
     Flags%ICASSCF = 1
  end select

  ! excitations
  Flags%ISERPA = 0
  Flags%IAPSG  = 0

  Flags%Algorithm = Input%CalcParams%Algorithm
  if(Flags%Algorithm == ALG_SPINRES) then
        Flags%Parser = PARSER_AT
  end if
  if(Input%CalcParams%Parser == PARSER_AT) then
        Flags%Parser = PARSER_AT
  end if



  ! JobType
  select case(Input%CalcParams%JobType)
  case(JOB_TYPE_AC)
     Flags%IFlAC  = 1
     Flags%IFlSnd = 0
     Flags%IVEMB  = Input%CalcParams%IVEMB
     if(Input%CalcParams%DFApp==2) then
        if(Input%CalcParams%PostCAS) then
           Flags%IFunSR = 4
           Flags%IDBBSC  = Input%CalcParams%DBBSC
        else
           Flags%IFunSR = 2
        endif
        Flags%IFunSRKer = Input%CalcParams%Kernel
     endif
!     if(Input%CalcParams%DFApp==2) Flags%IFunSRKer = 1

  case(JOB_TYPE_ACFREQ)
     Flags%IFlAC  = 1
     Flags%IFlACFREQ = 1

  case(JOB_TYPE_ACFREQNTH)
     Flags%IFlAC  = 1
     Flags%IFlACFREQNTH = 1
     Flags%IDBBSC = Input%CalcParams%DBBSC

  case(JOB_TYPE_AC1FREQNTH)
     Flags%IFlAC  = 1
     Flags%IFlAC1FREQNTH = 1

  case(JOB_TYPE_RESPONSE)
     Flags%IFlRESPONSE = 1
     ! SET sr FUNCITONAL
     Flags%IFunSR = Input%CalcParams%DFApp
     Flags%IFunSRKer = Input%CalcParams%Kernel

  case(JOB_TYPE_AC0,JOB_TYPE_SRAC0,JOB_TYPE_MP2,JOB_TYPE_MSAC0,JOB_TYPE_SAMSAC0)
     Flags%IFlAC   = 1
     Flags%IFlSnd  = 1
     Flags%IFlAC0D = 0
     Flags%IDBBSC  = Input%CalcParams%DBBSC
     Flags%IVEMB   = Input%CalcParams%IVEMB
     Flags%FullA1  = Input%CalcParams%FullA1
     print*,'Input%CalcParams%PostCAS', Input%CalcParams%PostCAS
     print*,'Input%CalcParams%DFApp  ', Input%CalcParams%DFApp
     print*,'Flags%IFunSRKer         ', Input%CalcParams%Kernel
     ! SET sr FUNCTIONAL
     if(Input%CalcParams%DFApp==1) then
        Flags%IFunSR = 1
     elseif(Input%CalcParams%DFApp==2) then
        Flags%IFunSR = 2
     endif
     ! POSTCAS FLAGS
     if(Input%CalcParams%PostCAS) then
        Flags%IFunSRKer = Input%CalcParams%Kernel
        Flags%IFunSR = 4
        ! use IFunSR2 for srDFA
        if(Input%CalcParams%DFApp==1) then
           Flags%IFunSR2 = 1
        elseif(Input%CalcParams%DFApp==2) then
           Flags%IFunSR2 = 2
        endif
     endif
     if(Input%CalcParams%JobType==JOB_TYPE_SRAC0) then
       Flags%ICorrMD  = 1
       Flags%IFlFCorr = Input%CalcParams%FunCorr ! set fCAS/fCAS+fAC0
     endif
     ! MS-AC0
     if(Input%CalcParams%JobType==JOB_TYPE_MSAC0 .or. &
        Input%CalcParams%JobType==JOB_TYPE_SAMSAC0) then
       Flags%IMSAC = 1
     endif
!     if(Input%CalcParams%DFApp==2) Flags%IFunSRKer = 1

  case(JOB_TYPE_AC0D)
    ! HERE WILL BE CHANGED TO:
     Flags%IFlAC   = 1
     Flags%IFlSnd  = 1
     Flags%IFlAC0D = 1
     Flags%ISymmAC0D = 1
     if(Input%CalcParams%DFApp==2) then
        if(Input%CalcParams%PostCAS) then
           Flags%IFunSR = 4
        else
           Flags%IFunSR = 2
        endif
        Flags%IFunSRKer = Input%CalcParams%Kernel
     endif

  case(JOB_TYPE_AC0DP)
     Flags%IFlAC   = 1
     Flags%IFlSnd  = 1
     Flags%IFlAC0D = 1
     Flags%ISymmAC0D = 1
     Flags%IFlAC0DP = 1

  case(JOB_TYPE_AC0DNOSYMM)
    ! HERE WILL BE CHANGED TO:
     Flags%IFlAC   = 1
     Flags%IFlSnd  = 1
     Flags%IFlAC0D = 1
     Flags%ISymmAC0D = 0
     if(Input%CalcParams%DFApp==2) then
        if(Input%CalcParams%PostCAS) then
           Flags%IFunSR = 4
        else
           Flags%IFunSR = 2
        endif
        Flags%IFunSRKer = Input%CalcParams%Kernel
     endif

  ! same as ERPA
  case(JOB_TYPE_AC1)
     Flags%IFlAC  = 0
     Flags%IFlSnd = 0
     Flags%IDBBSC  = Input%CalcParams%DBBSC
     if(Input%CalcParams%DFApp==2) then
        if(Input%CalcParams%PostCAS) then
           Flags%IFunSR = 4
        else
           Flags%IFunSR = 2
        endif
        Flags%IFunSRKer = Input%CalcParams%Kernel
     endif
!     if(Input%CalcParams%DFApp==2) Flags%IFunSRKer = 1

  case(JOB_TYPE_EERPA_OLD)
     Flags%IFlAC  = 0
     Flags%IFlSnd = 0
     Flags%IFlFrag1 = 1
     Flags%IFl12 = 2

  case(JOB_TYPE_EERPA)
     Flags%IFlAC  = 0
     Flags%IFlSnd = 0
     Flags%IFlFrag1 = 1
     Flags%IFl12 = 1




  case(JOB_TYPE_SAPT,JOB_TYPE_SAPTOS)
     Flags%ISAPT  = 1
     Flags%IFlAC  = 0
     Flags%IFlSnd = 0
     Flags%IDBBSC = Input%CalcParams%DBBSC

     ! open-shell SAPT
     if (Input%CalcParams%JobType==JOB_TYPE_SAPTOS) then
        Flags%ISAPTOS = 1
     endif

     ! Response for SAPT
     select case(Input%CalcParams%Response)
     case(RESP_ERPA)
        Flags%ISERPA = 0
     case(RESP_DFT)
        Flags%ISERPA = 0
        Flags%IFunSR = 1
        if(Input%CalcParams%DFApp>0) then
          Flags%IFunSR = Input%CalcParams%DFApp
        endif
     case(RESP_APSG)
        Flags%ISERPA = 2
     end select

  case(JOB_TYPE_PDFT)
     Flags%IFlAC  = 0
     Flags%IFlSnd = 0
     Flags%IFunSR = 3
     Flags%IVEMB  = Input%CalcParams%IVEMB

  case(JOB_TYPE_CASPIDFT)
     Flags%IFunSR = 5

  case(JOB_TYPE_CASPIDFTOPT)
     Flags%IFunSR = 6

  case(JOB_TYPE_NLOCCORR)
     Flags%IFunSR = 7

  case(JOB_TYPE_PPERPA, JOB_TYPE_AC0PP, JOB_TYPE_ACPP, JOB_TYPE_PPERPA_RDMDUMP,&
      JOB_TYPE_HHERPA_RDMDUMP, JOB_TYPE_DUCC)
      Flags%Parser = PARSER_AT

  end select

  ! phAC0, MS-AC0 and SA-MS-AC0 with the THC code (PySCF only): FOFO + Cholesky
  ! THC integrals, or Algorithm THC + TwoMoInt INCORE, where the same code runs
  ! on the exact integrals read from pyscf_data.h5 (thc_exact_ints).
  ! AT parser, direct PySCF reader, dispatch_acxx instead of DMSCF
  ph_thc_at = ((Flags%JobType == JOB_TYPE_AC0 .or. Flags%JobType == JOB_TYPE_MSAC0 &
        .or. Flags%JobType == JOB_TYPE_SAMSAC0) &
        .and. Flags%IPYSCF == 1 .and. &
        ((Flags%ITwoEl == TWOMO_FOFO .and. Flags%ICholeskyTHC == 1) .or. &
         (Flags%ITwoEl == TWOMO_INCORE .and. Flags%Algorithm == ALG_THC)))
  if (ph_thc_at) Flags%Parser = PARSER_AT

  ! MS-AC0: State n.m is the reference; the partners are the other states of
  ! irrep m in pyscf_data.h5. Only InSt(:,1) reaches AuxData%nst, so a list
  ! would be silently ignored.
  if (ph_thc_at .and. Flags%JobType == JOB_TYPE_MSAC0 .and. &
        Input%SystemInput(1)%NStates > 1) then
        write(LOUT,'(1x,a)') 'ERROR! MSAC0 takes one State (the reference n.m);'
        write(LOUT,'(1x,a)') 'the partner states are all other states of irrep m.'
        stop
  end if

  ! AAModes (MSAC0 only, check_Input) exists only in the ph THC code
  if (Input%CalcParams%AAModes .and. .not. ph_thc_at) then
        write(LOUT,'(1x,a)') 'ERROR! AAModes TRUE needs Interface PYSCF and either'
        write(LOUT,'(1x,a)') 'TwoMoInt FOFO + Cholesky THC or TwoMoInt INCORE + Algorithm THC.'
        stop
  end if

  ! SA-MS-AC0 exists only in the ph THC code; its model space is every state
  ! in pyscf_data.h5 (one fcisolver), so no State is taken.
  if (Flags%JobType == JOB_TYPE_SAMSAC0) then
        if (.not. ph_thc_at) then
              write(LOUT,'(1x,a)') 'ERROR! SAMSAC0 needs Interface PYSCF and either'
              write(LOUT,'(1x,a)') 'TwoMoInt FOFO + Cholesky THC or TwoMoInt INCORE + Algorithm THC.'
              stop
        end if
        if (Input%SystemInput(1)%DeclareSt) then
              write(LOUT,'(1x,a)') 'ERROR! SAMSAC0 takes no State: the model space is every'
              write(LOUT,'(1x,a)') 'state in pyscf_data.h5.'
              stop
        end if
  end if

  if (Flags%Parser == PARSER_AT) then
        if (Flags%IPYSCF == 1) then
              select case(Flags%JobType)
              case(JOB_TYPE_PPERPA, JOB_TYPE_AC0PP, JOB_TYPE_ACPP, JOB_TYPE_PPERPA_RDMDUMP,&
                    JOB_TYPE_HHERPA_RDMDUMP, JOB_TYPE_DUCC, JOB_TYPE_MP2, JOB_TYPE_TDDFT)
                    Flags%ReaderType = RT_DIRECT
              case default
                    Flags%ReaderType = RT_WRAPPER
              end select
              if (ph_thc_at) Flags%ReaderType = RT_DIRECT
              Flags%Reader = R_PYSCF
        end if

        if (Flags%IORCA == 1) then

              select case (Input%CalcParams%JobType)
              case (JOB_TYPE_PPERPA, JOB_TYPE_AC0PP, JOB_TYPE_ACPP, &
                    JOB_TYPE_PPERPA_RDMDUMP, JOB_TYPE_HHERPA_RDMDUMP)

                    Flags%ReaderType = RT_DIRECT
                    Flags%Reader = R_ORCA

              case (JOB_TYPE_DUCC) 
                    Flags%ReaderType = RT_DIRECT
                    Flags%Reader = R_ORCAD
              case default

                    Flags%ReaderType = RT_WRAPPER
                    Flags%Reader = R_ORCA
                    
              end select

              if (Flags%Algorithm == ALG_SPINRES) then
                    Flags%ReaderType = RT_DIRECT
                    Flags%Reader = R_ORCAS
              end if
        end if

        if (Flags%ICHRONUSQ == 1) then
              Flags%ReaderType = RT_DIRECT
              Flags%Reader = R_CHRONUSQ
        end if
  end if

  select case (Flags%JobType)
  case (JOB_TYPE_PPERPA, JOB_TYPE_AC0PP, JOB_TYPE_ACPP, &
        JOB_TYPE_PPERPA_RDMDUMP, JOB_TYPE_HHERPA_RDMDUMP, &
        JOB_TYPE_DUCC)
        Flags%Dispatch = DISPATCH_AT
  case (JOB_TYPE_MP2)
        if (Input%CalcParams%RDMType == RDM_TYPE_RKS)then
              Flags%Dispatch = DISPATCH_DD
        else
              Flags%Dispatch = DISPATCH_AT
        end if
  case (JOB_TYPE_TDDFT)
        Flags%Dispatch = DISPATCH_DD
  case default
        if (Flags%Algorithm == ALG_SPINRES) then
              Flags%Dispatch = DISPATCH_AT
        end if
  end select
  if (ph_thc_at) Flags%Dispatch = DISPATCH_AT

 ! Triplet response
  if(Input%CalcParams%Triplet) Flags%ITrpl = 1

 ! Inactive
  Flags%IFlCore = Input%CalcParams%Core
 ! MP2 (also with cbs 1/2): core always frozen via NCoreOrb, also in mu(r)
 ! (LOC_MU_CBS_CHOL reads the common IFlCore, copied from Flags%IFlCore in mainp)
  if (Flags%JobType == JOB_TYPE_MP2) Flags%IFlCore = 0

 !Flags%IFl12 = FLAG_DEBUG_FL12

endif

! SELECT ELECTRONIC STATE
Flags%NoSt = Input%SystemInput(1)%NoSt
Flags%Monomer = Input%SystemInput(1)%Monomer

if(allocated(Input%CalcParams%JobTitle)) then
  Flags%JobTitle = Input%CalcParams%JobTitle
else
  Flags%JobTitle = 'EMPTY'
endif

! PRINT_ALL_FLAGS / IPrint
if(Input%CalcParams%IPrint.gt.0) then
   call print_Flags(Flags)
endif

end subroutine fill_Flags

subroutine create_System(Input,Flags,System,SAPT, AuxData)
implicit none

type(InputData)   :: Input
type(FlagsData)   :: Flags
type(SystemBlock) :: System
type(SaptData)    :: SAPT
type(TACppData)  :: AuxData


! fill System
if(Flags%ISAPT.Eq.0) then

   if(Input%CalcParams%imon/=1) then
     write(LOUT,'(a)') 'ERROR! TOO MANY SYSTEM BLOCKS!'
     write(LOUT,'(a)') 'SYSTEM? !'
     stop
   endif

   System%Monomer  = Input%SystemInput(1)%Monomer
   System%NoSt     = Input%SystemInput(1)%NoSt
   System%NStates  = Input%SystemInput(1)%NStates
   System%ISpinMs2 = -255
   if(Input%SystemInput(1)%DeclareSpin) then
      System%ISpinMs2 = Input%SystemInput(1)%ISpinMs2
   endif
   allocate(System%InSt(2,System%NStates))
   if(Input%SystemInput(1)%DeclareSt) then
      System%InSt = Input%SystemInput(1)%InSt
   else
      ! read 1st available state
      System%InSt(:,1) = -255
   endif
   ! only one TrSt alllowed
   allocate(System%InTrSt(2,1))
   if(Input%SystemInput(1)%DeclareTrSt) then
      System%InTrSt = Input%SystemInput(1)%InTrSt
   else
      ! read 1st available state
      System%InTrSt(:,1) = -255
   endif
!   Print*, 'InTrSt',System%InTrSt(1,1),System%InTrSt(2,1)

   System%ZNucl  = Input%SystemInput(1)%ZNucl
   System%Charge = Input%SystemInput(1)%Charge
   System%NBasis = Input%CalcParams%NBasis
   System%NCoreOrb = Input%SystemInput(1)%NCoreOrb
   System%NStronglyOccOrb = Input%SystemInput(1)%NStronglyOccOrb
   System%NElecBEmb = Input%SystemInput(1)%NElecBEmb
   System%Omega  = Input%SystemInput(1)%Omega
   System%PerVirt= Input%SystemInput(1)%PerVirt
   System%EigFCI = Input%SystemInput(1)%EigFCI
   System%ThrAct = Input%SystemInput(1)%ThrAct
   System%ThrSelAct = Input%SystemInput(1)%ThrSelAct
   System%ThrPP = Input%SystemInput(1)%ThrPP
   System%ThrVirt = Input%SystemInput(1)%ThrVirt
   System%ThrQVirt  = Input%SystemInput(1)%ThrQVirt
   System%ThrQInact = Input%SystemInput(1)%ThrQInact
   System%TwoMoInt = Input%SystemInput(1)%TwoMoInt
   System%IPrint = Input%CalcParams%IPrint
  
   System%Max_Cn = Input%CalcParams%Max_Cn
   System%NFreqOm = Input%CalcParams%NFreqOm
   if (allocated(Input%CalcParams%FreqOm)) then
   allocate(System%FreqOm(System%NFreqOm))
   System%FreqOm = Input%CalcParams%FreqOm
   endif

   System%XELE = (System%ZNucl - System%Charge)/2.0d0
   System%NELE = (System%ZNucl - System%Charge)/2

   ! checkif Active Declared
   if(.not.Input%SystemInput(1)%NActFromRDM) then
         System%NAct=Input%SystemInput(1)%NAct
         print*, 'NAct from input!',System%NAct
   endif

   AuxData%ThrSelAct = System%ThrSelAct
   AuxData%ThrQVirt = System%ThrQVirt
   AuxData%ThrQInact = System%ThrQInact
   AuxData%NCoreOrb = System%NCoreOrb
   AuxData%PYSCF = Flags%IPYSCF
   AuxData%Batchdim = Input%CalcParams%BatchDim
   AuxData%nst        = System%InSt(:,1) 
   AuxData%samsac0    = (Flags%JobType == JOB_TYPE_SAMSAC0)
   AuxData%ms_aa      = (Flags%JobType == JOB_TYPE_MSAC0 .and. Input%CalcParams%AAModes)

   if(Flags%Parser.Eq.PARSER_AT) then
         AuxData%HType = Input%CalcParams%Htype
         AuxData%omegaorders = Input%CalcParams%Max_Cnpp
         AuxData%triplet = Input%CalcParams%triplet
         AuxData%ThrPP = System%ThrPP
   end if


  ! write(*,*) "ZNucl:",Input%SystemInput(1)%ZNucl
  ! write(*,*) "Sys-val:",System%XELE, System%NELE

! fill SAPT
elseif(Flags%ISAPT.Eq.1) then

 SAPT%InterfaceType = Input%CalcParams%InterfaceType
 SAPT%SaptLevel = Input%CalcParams%SaptLevel
 SAPT%SaptExch  = Input%CalcParams%SaptExch
 SAPT%ic6 = Input%CalcParams%vdWCoef
 SAPT%Max_Cn = Input%CalcParams%Max_Cn
 SAPT%CAlpha = Input%CalcParams%CAlpha
 SAPT%CmatSolver = Input%CalcParams%CmatSolver

 SAPT%Visual = Input%CalcParams%Visual

 SAPT%IPrint = Input%CalcParams%IPrint

 if(SAPT%InterfaceType==2) SAPT%HFCheck = .false.
 ! temporary RSH
 if(Flags%IFunSR<3.and.Flags%IFunSR>0) then
   SAPT%doRSH = .true.
   SAPT%monA%doRSH = .true.
   SAPT%monB%doRSH = .true.
 endif

 associate( monA => SAPT%monA, &
            monB => SAPT%monB )
   select case(Input%SystemInput(1)%Monomer)
   case(1)

      monA%NoSt     = Input%SystemInput(1)%NoSt
      monA%NStates  = Input%SystemInput(1)%NStates
      monA%ISpinMs2 = -255
      if(Input%SystemInput(1)%DeclareSpin) then
         monA%ISpinMs2 = Input%SystemInput(1)%ISpinMs2
      endif
      allocate(monA%InSt(2,System%NStates))
      if(Input%SystemInput(1)%DeclareSt) then
         monA%InSt = Input%SystemInput(1)%InSt
      else
         ! assume 1.1 state
         monA%InSt(:,1) = -255
      endif
      monA%ZNucl   = Input%SystemInput(1)%ZNucl
      monA%Charge  = Input%SystemInput(1)%Charge
      monA%ACAlpha = Input%SystemInput(1)%ACAlpha
      monA%Omega   = Input%SystemInput(1)%Omega
      monA%PerVirt = Input%SystemInput(1)%PerVirt
      monA%EigFCI  = Input%SystemInput(1)%EigFCI
      monA%NBasis  = Input%CalcParams%NBasis
      monA%ThrAct      = Input%SystemInput(1)%ThrAct
      monA%ThrSelAct   = Input%SystemInput(1)%ThrSelAct
      monA%ThrVirt     = Input%SystemInput(1)%ThrVirt
      monA%ThrQVirt    = Input%SystemInput(1)%ThrQVirt
      monA%ThrQInact   = Input%SystemInput(1)%ThrQInact
      monA%DeclareTwoMo = Input%SystemInput(1)%DeclareTwoMo
      monA%TwoMoInt = Input%SystemInput(1)%TwoMoInt
      monA%PostCAS  = Input%SystemInput(1)%PostCAS
      monA%ISHF     = Input%SystemInput(1)%ISHF
      monA%Cubic    = Input%SystemInput(1)%Cubic
      monA%Wexcit   = Input%SystemInput(1)%Wexcit
      monA%NatOrb   = Input%SystemInput(1)%NatOrb

      monA%NCen    = Input%SystemInput(1)%NCen
      monA%UCen    = Input%SystemInput(1)%UCen
      monA%Monomer = Input%SystemInput(1)%Monomer
      monA%IPrint  = Input%CalcParams%IPrint

      monA%XELE = (SAPT%monA%ZNucl - SAPT%monA%Charge)/2.0d0
      monA%NELE = (SAPT%monA%ZNucl - SAPT%monA%Charge)/2

      if(.not.Input%SystemInput(1)%NActFromRDM) then
         monA%NAct=Input%SystemInput(1)%NAct
         monA%NActFromRDM = Input%SystemInput(1)%NActFromRDM
      endif

      monB%NoSt     = Input%SystemInput(2)%NoSt
      monB%NStates  = Input%SystemInput(2)%NStates
      monB%ISpinMs2 = -255
      if(Input%SystemInput(2)%DeclareSpin) then
         monB%ISpinMs2 = Input%SystemInput(2)%ISpinMs2
      endif
      allocate(monB%InSt(2,System%NStates))
      if(Input%SystemInput(2)%DeclareSt) then
         monB%InSt = Input%SystemInput(2)%InSt
      else
         ! assume 1.1 state
         monB%InSt(:,1) = -255
      endif
      monB%ZNucl   = Input%SystemInput(2)%ZNucl
      monB%Charge  = Input%SystemInput(2)%Charge
      monB%ACAlpha = Input%SystemInput(2)%ACAlpha
      monB%Omega   = Input%SystemInput(2)%Omega
      monB%PerVirt = Input%SystemInput(2)%PerVirt
      monB%EigFCI = Input%SystemInput(2)%EigFCI
      monB%NBasis = Input%CalcParams%NBasis
      monB%ThrAct = Input%SystemInput(2)%ThrAct
      monB%ThrSelAct = Input%SystemInput(2)%ThrSelAct
      monB%ThrVirt   = Input%SystemInput(2)%ThrVirt
      monB%ThrQVirt  = Input%SystemInput(2)%ThrQVirt
      monB%ThrQInact   = Input%SystemInput(2)%ThrQInact
      monB%DeclareTwoMo = Input%SystemInput(2)%DeclareTwoMo
      monB%TwoMoInt  = Input%SystemInput(2)%TwoMoInt
      monB%PostCAS   = Input%SystemInput(2)%PostCAS
      monB%ISHF      = Input%SystemInput(2)%ISHF
      monB%Cubic     = Input%SystemInput(2)%Cubic
      monB%Wexcit    = Input%SystemInput(2)%Wexcit
      monB%NatOrb    = Input%SystemInput(2)%NatOrb

      monB%NCen = Input%SystemInput(2)%NCen
      monB%UCen = Input%SystemInput(2)%UCen
      monB%Monomer = Input%SystemInput(2)%Monomer
      monB%IPrint = Input%CalcParams%IPrint

      monB%XELE = (monB%ZNucl - monB%Charge)/2.0d0
      monB%NELE = (monB%ZNucl - monB%Charge)/2

      if(.not.Input%SystemInput(2)%NActFromRDM) then
         monB%NAct=Input%SystemInput(2)%NAct
         monB%NActFromRDM = Input%SystemInput(2)%NActFromRDM
      endif

   ! write(LOUT,*) monA%ZNucl,'MONO(1)A,case1,'
   ! write(LOUT,*) monB%ZNucl,'MONO(1)B,case1'

   case(2)

      monA%NoSt   = Input%SystemInput(2)%NoSt
      monA%NStates = Input%SystemInput(2)%NStates
      allocate(monA%InSt(2,System%NStates))
      if(Input%SystemInput(2)%DeclareSt) then
         monA%InSt = Input%SystemInput(2)%InSt
      else
         ! assume 1.1 state
         monA%InSt(:,1) = -255
      endif
      monA%ZNucl   = Input%SystemInput(2)%ZNucl
      monA%Charge  = Input%SystemInput(2)%Charge
      monA%ACAlpha = Input%SystemInput(2)%ACAlpha
      monA%Omega   = Input%SystemInput(2)%Omega
      monA%PerVirt = Input%SystemInput(2)%PerVirt
      monA%EigFCI = Input%SystemInput(2)%EigFCI
      monA%NBasis = Input%CalcParams%NBasis
      monA%ThrAct = Input%SystemInput(2)%ThrAct
      monA%ThrSelAct = Input%SystemInput(2)%ThrSelAct
      monA%ThrVirt   = Input%SystemInput(2)%ThrVirt
      monA%ThrQVirt  = Input%SystemInput(2)%ThrQVirt
      monA%ThrQInact = Input%SystemInput(2)%ThrQInact
      monA%DeclareTwoMo = Input%SystemInput(2)%DeclareTwoMo
      monA%TwoMoInt = Input%SystemInput(2)%TwoMoInt
      monA%PostCAS = Input%SystemInput(2)%PostCAS
      monA%ISHF    = Input%SystemInput(2)%ISHF
      monA%Cubic   = Input%SystemInput(2)%Cubic
      monA%Wexcit  = Input%SystemInput(2)%Wexcit
      monA%NatOrb  = Input%SystemInput(2)%NatOrb

      monA%NCen    = Input%SystemInput(2)%NCen
      monA%UCen    = Input%SystemInput(2)%UCen
      monA%Monomer = Input%SystemInput(2)%Monomer
      monA%IPrint  = Input%CalcParams%IPrint

      monA%XELE = (monA%ZNucl - monA%Charge)/2.0d0
      monA%NELE = (monA%ZNucl - monA%Charge)/2

      if(.not.Input%SystemInput(2)%NActFromRDM) then
         monA%NAct=Input%SystemInput(2)%NAct
         monA%NActFromRDM = Input%SystemInput(2)%NActFromRDM
      endif

      monB%NoSt   = Input%SystemInput(1)%NoSt
      monB%NStates = Input%SystemInput(1)%NStates
      allocate(monB%InSt(2,System%NStates))
      if(Input%SystemInput(1)%DeclareSt) then
         monB%InSt = Input%SystemInput(1)%InSt
      else
         ! assume 1.1 state
         monB%InSt(:,1) = -255
      endif
      monB%ZNucl   = Input%SystemInput(1)%ZNucl
      monB%Charge  = Input%SystemInput(1)%Charge
      monB%ACAlpha = Input%SystemInput(1)%ACAlpha
      monB%Omega   = Input%SystemInput(1)%Omega
      monB%PerVirt = Input%SystemInput(1)%PerVirt
      monB%EigFCI  = Input%SystemInput(1)%EigFCI
      monB%ThrAct  = Input%SystemInput(1)%ThrAct
      monB%ThrSelAct = Input%SystemInput(1)%ThrSelAct
      monB%ThrVirt   = Input%SystemInput(1)%ThrVirt
      monB%ThrQVirt  = Input%SystemInput(1)%ThrQVirt
      monB%ThrQInact = Input%SystemInput(1)%ThrQInact
      monB%DeclareTwoMo = Input%SystemInput(1)%DeclareTwoMo
      monB%TwoMoInt = Input%SystemInput(1)%TwoMoInt
      monB%PostCAS  = Input%SystemInput(1)%PostCAS
      monB%ISHF     = Input%SystemInput(1)%ISHF
      monB%Cubic    = Input%SystemInput(1)%Cubic
      monB%Wexcit   = Input%SystemInput(1)%Wexcit
      monB%NatOrb   = Input%SystemInput(1)%NatOrb

      monB%NCen     = Input%SystemInput(1)%NCen
      monB%UCen     = Input%SystemInput(1)%UCen
      monB%Monomer  = Input%SystemInput(1)%Monomer
      monB%IPrint   = Input%CalcParams%IPrint

      monB%XELE = (monB%ZNucl - monB%Charge)/2.0d0
      monB%NELE = (monB%ZNucl - monB%Charge)/2

      if(.not.Input%SystemInput(1)%NActFromRDM) then
         monB%NActFromRDM = Input%SystemInput(1)%NActFromRDM
         monB%NAct=Input%SystemInput(1)%NAct
      endif

   end select
 end associate

 ! set in/out-of-core
 ! SAPT-CAS: unless defined in input, set FOFO as default!
 if(Flags%ICASSCF==1.and.Flags%ISERPA==0) then
    if(.not.SAPT%monA%DeclareTwoMo) SAPT%monA%TwoMoInt = TWOMO_FOFO
    if(.not.SAPT%monB%DeclareTwoMo) SAPT%monB%TwoMoInt = TWOMO_FOFO
 endif

 ! set SameOm for SAPT-RSH
 if(SAPT%doRSH) then
    if(SAPT%monA%Omega/=SAPT%monB%Omega) then
      SAPT%SameOm = .false.
      SAPT%monA%SameOm = .false.
      SAPT%monB%SameOm = .false.
    endif
 endif

 ! set Wexcit terms
 if(SAPT%monA%Wexcit.or.SAPT%monB%Wexcit) SAPT%Wexcit = .true.

System = SAPT%monB

endif

call print_System(Flags,System,SAPT)

end subroutine create_System

subroutine print_System(Flags,System,SAPT)
implicit none

type(FlagsData) :: Flags
type(SystemBlock) :: System
type(SaptData) :: SAPT
integer :: i

write(LOUT,'()')
write(LOUT,'(1x,a)') 'SYSTEM '
write(LOUT,'(8a10)') ('**********',i=1,8)

if(Flags%ISAPT.Eq.0) then
   write(LOUT,'(1x,a,1x,i3)') 'NUCLEAR CHARGE: ', System%ZNucl
   write(LOUT,'(1x,a,8x,i3)') 'CHARGE: ', System%Charge

elseif(Flags%ISAPT.Eq.1) then
    write(LOUT,'(1x,a)') 'MONOMER A'
    write(LOUT,'(1x,a,1x,i2)') 'NUCLEAR CHARGE: ', SAPT%monA%ZNucl
    write(LOUT,'(1x,a,8x,i3)') 'CHARGE: ', SAPT%monA%Charge
    write(LOUT,'(1x,a,3x,i3)') 'NO.OF ATOMS: ', SAPT%monA%NCen
    write(LOUT,'(1x,a,2x,f9.4)') 'THRESH ACTIVE: ', SAPT%monA%ThrAct
    write(LOUT,'()')
    write(LOUT,'(1x,a)') 'MONOMER B'
    write(LOUT,'(1x,a,1x,i2)') 'NUCLEAR CHARGE: ', SAPT%monB%ZNucl
    write(LOUT,'(1x,a,8x,i3)') 'CHARGE: ', SAPT%monB%Charge
    write(LOUT,'(1x,a,3x,i3)') 'NO.OF ATOMS: ', SAPT%monB%NCen
    write(LOUT,'(1x,a,2x,f9.4)') 'THRESH ACTIVE: ', SAPT%monB%ThrAct

endif

!   write(LOUT,'()')
!   write(LOUT,'(1x,a,1x,i3)') 'NO. OF CONTRACTIONS: ', System%NBasis

   if(Flags%IRes.Ne.1) then
!      write(LOUT,'()')
!      write(LOUT,'(1x,a)') 'DENSITY MATRIX FUNCTIONAL CALCULATION'
!      write(LOUT,'(1x,a,1x,i3)') 'FUNCTIONAL', Flags%IFun
   elseif(Flags%IRes.Eq.1) then
      write(LOUT,'(1x,a)') 'RESTART REQUESTED'
   endif

if(Flags%ISAPT.Eq.0) then
!   write(LOUT,'()')
   write(LOUT,'(1x,a,1x,i5)') 'PRINT LEVEL: ', System%IPrint

elseif(Flags%ISAPT.Eq.1) then
!   write(LOUT,'()')
   write(LOUT,'(1x,a,1x,i5)') 'PRINT LEVEL: ', SAPT%monA%IPrint

endif

   write(LOUT,'()')

end subroutine print_System

subroutine print_Flags(Flags)
implicit none
type(FlagsData) :: Flags

write(LOUT, '()')
write(LOUT, '(1x,a,6x,i3)') "IDALTON ", &
             (Flags%IDALTON)
write(LOUT, '(1x,a,6x,i3)') "IRes    ", &
             (Flags%IRes)
write(LOUT, '(1x,a,6x,i3)') "IAO     ", &
             (Flags%IAO)
write(LOUT, '(1x,a,6x,i3)') "INO     ", &
             (Flags%INO)
write(LOUT, '(1x,a,6x,i3)') "NoSym   ", &
             (Flags%NoSym)
write(LOUT, '(1x,a,6x,i3)') "IGVB    ", &
             (Flags%IGVB)
write(LOUT, '(1x,a,6x,i3)') "IFun    ", &
             (Flags%IFun)
write(LOUT, '(1x,a,6x,i3)') "IFunSR  ", &
             (Flags%IFunSR)
write(LOUT, '(1x,a,5x,i3)') "IFunSRKer", &
             (Flags%IFunSRKer)
write(LOUT, '(1x,a,6x,i3)') "IModG   ", &
             (Flags%IModG)
write(LOUT, '(1x,a,6x,i3)') "NGOcc   ", &
             (Flags%NGOcc)
write(LOUT, '(1x,a,6x,i3)') "ILoc    ", &
             (Flags%ILoc)
write(LOUT, '(1x,a,6x,i3)') "IFreeze ", &
             (Flags%IFreeze)
write(LOUT, '(1x,a,6x,i3)') "IAPSG   ", &
             (Flags%IAPSG)
write(LOUT, '(1x,a,6x,i3)') "ISERPA  ", &
             (Flags%ISERPA)
write(LOUT, '(1x,a,6x,i3)') "IA      ", &
             (Flags%IA)
write(LOUT, '(1x,a,6x,i3)') "ICASSCF ", &
             (Flags%ICASSCF)
write(LOUT, '(1x,a,6x,i3)') "IDMRG   ", &
             (Flags%IDMRG)
write(LOUT, '(1x,a,6x,i3)') "IFlAC   ", &
             (Flags%IFlAC)
write(LOUT, '(1x,a,6x,i3)') "IFLSnd  ", &
             (Flags%IFlSnd)
write(LOUT, '(1x,a,6x,i3)') "IFlCore ", &
             (Flags%IFlCore)
write(LOUT, '(1x,a,6x,i3)') "IFlFrag ", &
             (Flags%IFlFrag1)
write(LOUT, '(1x,a,6x,i3)') "IFl12   ", &
              (Flags%IFl12)
write(LOUT, '(1x,a,6x,i3)') "ISAPT   ", &
              (Flags%ISAPT)

end subroutine print_Flags

subroutine free_System(System)
implicit none
type(SystemBlock) :: System 

deallocate(System%InSt)

end subroutine free_System

end module systemdef
