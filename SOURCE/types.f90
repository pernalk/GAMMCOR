module types
! written by M. Hapka, M. Modrzejewski,
!            A. Tucholska      
!            K. Pernal

use print_units
use basis_definitions, only: TBasisAssignment

integer, parameter :: INTER_TYPE_DAL  = 1
integer, parameter :: INTER_TYPE_MOL  = 2
integer, parameter :: INTER_TYPE_OWN  = 3
integer, parameter :: INTER_TYPE_ORCA = 4
integer, parameter :: INTER_TYPE_PYSCF = 5
integer, parameter :: INTER_TYPE_CHRONUSQ = 6

integer, parameter :: TYPE_NO_SYM = 1
integer, parameter :: TYPE_SYM = 0

integer, parameter :: JOB_TYPE_AC    = 1
integer, parameter :: JOB_TYPE_AC0   = 2
integer, parameter :: JOB_TYPE_AC1   = 3
integer, parameter :: JOB_TYPE_ERPA  = 3
integer, parameter :: JOB_TYPE_EERPA = 4
integer, parameter :: JOB_TYPE_SAPT  = 5
integer, parameter :: JOB_TYPE_PDFT  = 6
integer, parameter :: JOB_TYPE_CASPIDFT    = 7
integer, parameter :: JOB_TYPE_CASPIDFTOPT = 8
integer, parameter :: JOB_TYPE_EERPA_OLD   = 9
integer, parameter :: JOB_TYPE_AC0D        = 10
integer, parameter :: JOB_TYPE_AC0DNOSYMM  = 11
integer, parameter :: JOB_TYPE_NLOCCORR    = 12
integer, parameter :: JOB_TYPE_AC0DP       = 13
integer, parameter :: JOB_TYPE_ACFREQ      = 14
integer, parameter :: JOB_TYPE_ACFREQNTH   = 15
integer, parameter :: JOB_TYPE_AC1FREQNTH  = 16
integer, parameter :: JOB_TYPE_RESPONSE    = 17
integer, parameter :: JOB_TYPE_SRAC0       = 18
integer, parameter :: JOB_TYPE_MP2         = 19
integer, parameter :: JOB_TYPE_SAPTOS      = 21
integer, parameter :: JOB_TYPE_MSAC0       = 22
integer, parameter :: JOB_TYPE_PPERPA     = 23
integer, parameter :: JOB_TYPE_AC0PP     = 24
integer, parameter :: JOB_TYPE_PPERPA_RDMDUMP     = 25
integer, parameter :: JOB_TYPE_DUCC     = 26
integer, parameter :: JOB_TYPE_HHERPA_RDMDUMP     = 27
integer, parameter :: JOB_TYPE_ACPP     = 28
integer, parameter :: JOB_TYPE_AC_REL     = 29
integer, parameter :: JOB_TYPE_AC0_REL     = 30
integer, parameter :: JOB_TYPE_TDDFT     = 31
! 32-34 are the relativistic jobs of branch chronusQ; same value there
integer, parameter :: JOB_TYPE_SAMSAC0   = 35

integer, parameter :: PARSER_MH = 0
integer, parameter :: PARSER_AT = 1

integer, parameter :: DISPATCH_KP = 0
integer, parameter :: DISPATCH_AT = 1
integer, parameter :: DISPATCH_DD = 2

integer, parameter :: ALG_REGULAR = 0
integer, parameter :: ALG_SPINRES = 1
integer, parameter :: ALG_PPSIMPLE = 2
! ph-AC0 THC code with exact PySCF integrals (TwoMoInt INCORE, thc_exact_ints)
integer, parameter :: ALG_THC = 3

integer, parameter :: INT_DEFAULT = 0
integer, parameter :: INT_FCIDUMP = 1

integer, parameter :: RT_WRAPPER = 0
integer, parameter :: RT_DIRECT = 1

integer, parameter :: R_PYSCF = 0
integer, parameter :: R_PYSCFS = 1
integer, parameter :: R_ORCA = 2
integer, parameter :: R_ORCAS = 3
integer, parameter :: R_ORCAD = 4
integer, parameter :: R_CHRONUSQ = 5

integer, parameter :: PPAC = 1
integer, parameter :: HHAC = 0
integer, parameter :: PHAC = 2

#ifdef DEBUG
integer, parameter :: PRT_MSG = 1
#else
integer, parameter :: PRT_MSG = 0
#endif
integer, parameter :: SAPTLEVEL0 = 0
integer, parameter :: SAPTLEVEL1 = 1
integer, parameter :: SAPTLEVEL2 = 2

! solver for C(omega) in E2disp(Cmat) with Cholesky vectors
integer, parameter :: CMAT_SOLVER_DIIS = 0
integer, parameter :: CMAT_SOLVER_CHOL = 1
integer, parameter :: CMAT_SOLVER_LU   = 2

integer, parameter :: FLAG_CORE = 1
integer, parameter :: FLAG_NOBASIS  = 0
integer, parameter :: FLAG_REDVIRT  = 0
logical, parameter :: FLAG_VISUAL  = .FALSE.
integer, parameter :: FLAG_RDM2TYP  = 0
integer, parameter :: FLAG_ORBRELAX = 0
integer, parameter :: FLAG_ORBINCL  = 0
logical, parameter :: FLAG_RESTART = .FALSE.
logical, parameter :: FLAG_TRIPLET = .FALSE.
integer, parameter :: FLAG_PRINT_LEVEL = 0
integer, parameter :: FLAG_DEBUG_FL12  = 1

integer, parameter :: RDM_TYPE_GVB  = 1
integer, parameter :: RDM_TYPE_APSG = 2
integer, parameter :: RDM_TYPE_CAS  = 3
integer, parameter :: RDM_TYPE_DMRG = 4
integer, parameter :: RDM_TYPE_HF   = 5
integer, parameter :: RDM_TYPE_UHF  = 6
integer, parameter :: RDM_TYPE_UKS  = 7
integer, parameter :: RDM_TYPE_RKS  = 8

integer, parameter :: TWOMO_INCORE = 1
integer, parameter :: TWOMO_FFFF   = 2
integer, parameter :: TWOMO_FOFO   = 3

integer, parameter :: FLAG_CHOLESKY = 0
integer, parameter :: FLAG_THC      = 0
integer, parameter :: FLAG_CHOLESKY_BIN   = 0
integer, parameter :: FLAG_CHOLESKY_OTF   = 0
integer, parameter :: FLAG_H0TEST         = 1
integer, parameter :: CHOL_ACCU_DEFAULT   = 1
integer, parameter :: CHOL_ACCU_TIGHT     = 2
integer, parameter :: CHOL_ACCU_LUDICROUS = 3
integer, parameter :: CHOL_ACCU_DEBUG = 4
double precision :: DCholeskyThr = -1.e0
double precision :: DTHCThr = -1.e0
! THC factorization (Xgp, Zgk): compute (NONE), compute+write+stop (DUMP), read (LOAD)
integer, parameter :: THC_IO_NONE = 0
integer, parameter :: THC_IO_DUMP = 1
integer, parameter :: THC_IO_LOAD = 2

integer, parameter :: GRID_PARAMS_SG1    = 1
integer, parameter :: GRID_PARAMS_MEDIUM = 2
integer, parameter :: GRID_PARAMS_FINE   = 3
integer, parameter :: GRID_PARAMS_XFINE  = 4
integer, parameter :: GRID_PARAMS_MOLPRO = 5
integer, parameter :: GRID_PARAMS_DALTON = 6

integer, parameter :: UNITS_ANGSTROM = 1
integer, parameter :: UNITS_BOHR     = 2

integer, parameter :: DF_NONE       = 0
integer, parameter :: DF_SRLDA      = 1
integer, parameter :: DF_SRPBE      = 2
integer, parameter :: DF_PBE        = 3

integer, parameter :: MONOMER_A = 1
integer, parameter :: MONOMER_B = 2
integer, parameter :: DIMER_AB  = 3

integer, parameter :: RESP_ERPA = 1
integer, parameter :: RESP_APSG = 2
integer, parameter :: RESP_DFT  = 3

integer, parameter :: H_DYALL = 0
integer, parameter :: H_GPF = 1
integer, parameter :: H_MID = 2

logical, parameter :: FLAG_POSTCAS  = .FALSE.

integer,parameter :: maxcen = 500 ! to match Dalton

character(*),parameter :: PossibleInterface(6) = &
[character(8) :: &
'DALTON', 'MOLPRO', 'OWN', 'ORCA', 'PYSCF', 'CHRONUSQ']

character(*),parameter :: PossibleJobType(35) = &
[character(9) :: &
'AC', 'AC0', 'ERPA', 'EERPA', 'SAPT', 'PDFT', 'CASPiDFT','CASPiDFTOpt','EERPA-1', & 
'AC0D', 'AC0DNOSYMM', 'NLOCCORR', 'AC0DP', 'ACFREQ','ACFREQNTH','AC1FREQNTH', &
'RESPONSE','SRAC0', 'MP2', '-', 'SAPT-OS','MSAC0', &
 'PPERPA', 'AC0PP', 'PPERPADMP', 'DUCC', 'HHERPADMP', 'ACPP', 'AC_REL', 'AC0_REL', &
 'TDDFT', '-', '-', '-', 'SAMSAC0']

character(*),parameter :: PossibleRDMType(8) = &
[character(8) :: &
'GVB', 'APSG', 'CASSCF', 'DMRG', 'HF', 'UHF', 'UKS', 'RKS']

character(*),parameter :: PossibleDFAType(3) = &
[character(8) :: &
'srLDA', 'srPBE', 'PBE']

character(*),parameter :: PossibleCholAccu(4) = &
[character(9) :: &
'DEFAULT', 'TIGHT', 'LUDICROUS', 'DEBUG']

character(*),parameter :: PossibleGridType(6) = &
[character(8) :: &
'SG1', 'MEDIUM', 'FINE', 'XFINE', 'MOLPRO', 'DALTON']

character(*),parameter :: PossibleUnits(2) = &
[character(8) :: &
'ANGSTROM', 'BOHR']

   character(*),parameter :: PossibleMonomers(3) = &
   [character(8) :: 'A', 'B', 'AB']

   character(:), allocatable :: InputPath
   !InputPath = "./input.inp"

   type CalculationBlock
         integer :: InterfaceType = INTER_TYPE_DAL
         integer :: NBasis    = FLAG_NOBASIS
         integer :: JobType   = JOB_TYPE_AC
         integer :: RDMType ! = RDM_TYPE_GVB
         integer :: RDMSource = INTER_TYPE_DAL
         integer :: Units     = UNITS_ANGSTROM
         integer :: Response  = RESP_ERPA
         integer :: DFApp     = DF_NONE
         integer :: Kernel    = 1
         integer :: TwoMoInt  = TWOMO_INCORE
         integer :: Core      = FLAG_CORE
         integer :: SymType   = TYPE_NO_SYM
         integer :: SaptLevel = SAPTLEVEL2
         integer :: SaptExch  = 0
         integer :: vdWCoef   = 0
         integer :: GridType  = GRID_PARAMS_MEDIUM
         integer :: RedVirt   = FLAG_REDVIRT
         integer :: Rdm2Type  = FLAG_RDM2TYP
         integer :: OrbRelax  = FLAG_ORBRELAX
         integer :: OrbIncl   = FLAG_ORBINCL
         integer :: FunCorr   = 0 ! SR-AC0,fCAS (default)
         integer :: DBBSC     = 0 ! AC0, CBS correction (0=inactive, default)
         integer :: IVEMB     = 0 ! DMRG-in-DFT
         integer :: MemVal = 2, MemType = 3 ! default: use 2 GB for 3-ind_tran (Cholesky)
         logical :: Visual     = FLAG_VISUAL
         logical :: Restart    = FLAG_RESTART
         logical :: Triplet    = FLAG_TRIPLET
         logical :: PostCAS    = FLAG_POSTCAS
         logical :: FullA1     = .false.   ! INCORE AC0CAS: full A^(1), symmetrized (AB1_CAS)
         ! MSAC0 (PySCF THC route): .true. keeps the aa modes on the left of
         ! Delta H_JI, with the transition 2-RDM in their amplitude (needs
         ! TRANSITIONS/<J>_<I>/TRDM2 in pyscf_data.h5). Default: no aa modes.
         logical :: AAModes    = .false.
         integer :: Algorithm  = ALG_REGULAR
         integer :: Intformat  = INT_DEFAULT
         integer :: Parser     = PARSER_MH
         integer :: IPrint     = 0
         double precision :: RPAThresh  = 1.0D-6
         double precision :: ThreshVirt = 1.0D-6
         integer :: imon = 1
         character(:), allocatable :: JobTitle
         character(:), allocatable :: BasisSet,BasisSetPath
         character(:), allocatable :: IntegralsFilePath
         integer :: Max_Cn = 3
         integer :: Max_Cnpp = 0
         integer :: Htype = 0
         integer :: BatchDim = 1000
         integer :: NFreqOm
         double precision,allocatable :: FreqOm(:)
         logical :: CAlpha = .false.
         integer :: CmatSolver = CMAT_SOLVER_DIIS
         logical :: DeclareGrid = .false.
end type CalculationBlock

type SystemBlock
      integer :: NoSt     = 1
      integer :: NStates  = 1
      integer :: ISpinMs2 = 0
      integer :: EigFCI = 1
      integer :: Charge = 0
      integer :: ZNucl  = 0
      integer :: NBasis = 0
      integer :: NChol  = 0
      integer :: NCholErf = 0
      integer :: Monomer = DIMER_AB
      integer :: NELE
      double precision :: XELE
      double precision :: PotNuc
      double precision :: SumOcc  = 0d0 
      double precision :: ACAlpha = 1d0
      double precision :: Omega   = 1d0
      double precision :: PerVirt = 0d0
      double precision :: ECASSCF = 0d0
      double precision :: AvMu    = 0d0
      double precision :: exfac   = 0d0
      integer :: NSym
      integer :: NSymBas(8),NSymOrb(8)
      integer :: NOrb, NGem
      integer :: NActOrb   = 1
      integer :: NCoreOrb  = 0
      ! CBS[H]: number of strongly occupied (all > 0.5) orbs
      integer :: NStronglyOccOrb = 0
      integer :: NAct, INAct
      integer :: NOccup
      integer :: NI,NA,NIA,NV ! alternative inactive, active, noccup
      integer :: ISwitchAct = 0
      integer :: NActS(8), INActS(8)

      ! APSG/GVB Dalton
      integer :: NISHT_G, NASHT_G

      ! DMRG-in-DFT : no of electrons in B
      integer :: NElecBEmb

      ! unrestricted
      integer :: NOa, NOb, NVa, NVb
      integer :: NOVa, NOVb
      integer :: ISkipped

      integer :: NDim, NDimX
      integer :: NDimN, DimEx
      integer :: NGrid
      integer :: NCen = 0
      integer :: UCen = 0
      integer :: NMonBas(8) = 0
      integer :: IPrint = 0
      integer :: IWarn = 0
      integer :: icnt
      integer :: num0,num1,num2
      integer :: NVZero = 0
      integer :: TwoMoInt = TWOMO_INCORE
      integer :: NatOrb = 0 ! if 1, natural orbs from Molpro

      ! V, H=T+V
      double precision, allocatable :: V(:,:),HNO0(:,:)

      ! ha = Va + Ja + Jb - Ka
      double precision, allocatable :: ha(:,:),hb(:,:)
      double precision, allocatable :: Ka(:,:),Kb(:,:)
      double precision, allocatable :: ta(:),tb(:)

      logical :: DeclareTwoMo     = .false.
      logical :: DeclareSt        = .false.
      logical :: DeclareNatOrb    = .false.
      logical :: DeclareTrSt      = .false.
      logical :: DeclareSpin      = .false.
      logical :: DeclareThrSelAct = .false.
      logical :: DeclareThrQVirt  = .false.
      logical :: DeclareThrQInact = .false.
      logical :: ISHF    = .false.
      logical :: Cubic   = .false.
      logical :: Wexcit  = .false.
      logical :: doRSH   = .false., SameOm = .true.
      logical :: PostCAS = .false.
      logical :: NActFromRDM = .true.
      logical :: reduceV = .false.
      logical :: switchAB= .false.

      ! for cubic SAPT
      double precision :: ACAlpha0  = 1.d-10
      double precision :: ACAlpha1  = 0.01d0
      double precision :: ACAlpha2  = 0.45d0

      ! ThrAct for active geminals selection
      double precision :: ThrAct    = 0.992d0
      double precision :: ThrSelAct = 1.d-8
      ! ThrVirt for reduction of virtual orbs
      double precision :: ThrVirt   = 1.d-6
      ! ThrQVirt for quasi-virtual orbs
      double precision :: ThrQVirt  = 1.d-7
      ! ThrQInact for quasi-inactive orbs (0.9998...)
      double precision :: ThrQInact = 1.d-4
      ! ThrPP for pp pairs
      double precision :: ThrPP = 1.d-8

      double precision :: esrDFT(3) ! srDFT xc energy

      integer,allocatable :: InSt(:,:),InTrSt(:,:)
      integer,allocatable :: IGem(:), IndAux(:)
      integer,allocatable :: IndX(:), IndN(:,:), IPair(:,:)
      integer,allocatable :: MultpC(:,:),NSymNO(:)
      integer,allocatable :: IndXh(:)
      integer,allocatable :: NumOSym(:),IndInt(:)
      integer,allocatable :: IndNx(:,:)
      !
      integer,allocatable :: IndNa(:,:), IndNb(:,:)
      ! TEST ONLY
      integer,allocatable :: IndNT(:,:)
      integer,allocatable :: Ind2(:)
      double precision,allocatable :: Occ(:), CICoef(:)
      double precision,allocatable :: OrbE(:)
      double precision,allocatable :: TwoMO(:)
      ! SAO = symmetrized atomic orbitals
      ! CMO = C(SAO,NO); CAONO = C(AO,NO); CMONO = C(MO,NO)
      double precision,allocatable :: CMO(:,:),CAONO(:,:)
      double precision,allocatable :: UMO(:,:,:),UOcc(:,:),UOrbE(:,:)
      double precision,allocatable :: Jos(:,:,:),Kos(:,:,:)
      double precision,allocatable :: OV(:,:),OO(:,:), &
                                      FO(:,:),FF(:,:), &
                                      FOErf(:,:),FFErf(:,:), &
                                      FOAB(:,:),FOBA(:,:), &
                                      FFAB(:,:),FFBA(:,:), &
                                      OOAB(:,:),OOBA(:,:)
      double precision,allocatable :: XMuMat(:,:) ! for CBS[H]
      double precision,allocatable :: OF(:,:)     ! for CBS[H]
      double precision,allocatable :: DChol(:,:)
      double precision,allocatable :: Pmat(:,:)
      double precision,allocatable :: Jmat(:,:),Kmat(:,:)
      double precision,allocatable :: Fmat(:,:)
      double precision,allocatable :: Wpot(:,:)
      double precision,allocatable :: VCoul(:) ! Coulomb (SR) potential
      double precision,allocatable :: VsrKS(:,:),Jsr(:,:)

      ! open-shell SAPT rdms
      double precision,allocatable :: rdm1_full(:,:)
      double precision,allocatable :: rdm2_full(:,:,:,:)
      double precision,allocatable :: rdm1_p(:,:),rdm1_m(:,:)
      double precision,allocatable :: g1a(:,:), g1b(:,:)
      double precision,allocatable :: g2aa(:,:),g2bb(:,:)
      double precision,allocatable :: g2ab(:,:),g2ba(:,:)
      double precision,allocatable :: g2aaba(:,:,:,:),g2bbab(:,:,:,:)

      ! RDM2 = RDM200
      double precision,allocatable :: RDM2(:),RDM201(:)
      double precision,allocatable :: RDM2val(:,:,:,:)

      double precision,allocatable :: dipm(:,:,:)
      double precision,allocatable :: Eig(:),EigX(:,:),EigY(:,:)
      double precision,allocatable :: AP(:,:),PP(:)
      !double precision  :: charg(maxcen),xyz(maxcen,3)
      double precision,allocatable :: charg(:),xyz(:,:)

      integer :: Max_Cn = 10
      !double precision :: FreqOm = 0.d0

      integer :: NFreqOm
      double precision,allocatable :: FreqOm(:)

end type SystemBlock

type CholeskyBlock

      integer :: Cholesky     = FLAG_CHOLESKY
      integer :: CholeskyTHC  = FLAG_THC
      integer :: CholeskyBIN  = FLAG_CHOLESKY_BIN
      integer :: CholeskyOTF  = FLAG_CHOLESKY_OTF
      integer :: CholeskyAccu = CHOL_ACCU_DEFAULT
      double precision :: CholeskyThr  = -1.e0
      double precision :: THCThr       = -1.e0
      logical :: H0external            = .false.
      integer :: H0test       = FLAG_H0TEST ! check 1el ints with CholeskyOTF
      integer :: THCIO        = THC_IO_NONE
      character(:), allocatable :: THCFile

end type CholeskyBlock

type FileNames

     character(:),allocatable :: rdmfile
     character(:),allocatable :: onefile
     character(:),allocatable :: sirifile,siriusfile
     character(:),allocatable :: occfile,coefile
     character(:),allocatable :: testfile
     character(:),allocatable :: twofile,twojfile,twokfile
     character(:),allocatable :: y01file,xy0file
     character(:),allocatable :: abfile
     character(:),allocatable :: propfile
     character(:),allocatable :: propfile0,propfile1,propfile2

end type FileNames

type FlagsData
! default setting: ERPA-GVB
     ! sapt_main.f90
     integer :: InterfaceType = INTER_TYPE_DAL
     ! mainp.f
     integer :: IDALTON = 1
     integer :: IPYSCF  = 0     
     integer :: IMOLPRO = 0
     integer :: IORCA   = 0
     integer :: ICHRONUSQ   = 0
     integer :: IRes    = 0
     integer :: IAO     = 0
     integer :: INO     = 0
     integer :: NoSym   = 1
     integer :: NoSt    = 1
     integer :: IGVB    = 1
     integer :: ISAPSG  = 0
     integer :: ITwoEl    = TWOMO_INCORE
     integer :: IRedVirt  = FLAG_REDVIRT
     integer :: IRdm2Typ  = FLAG_RDM2TYP
     integer :: IOrbRelax = FLAG_ORBRELAX
     integer :: IOrbIncl  = FLAG_ORBINCL
     integer :: ICholesky     = FLAG_CHOLESKY
     integer :: ICholeskyTHC  = FLAG_THC
     integer :: ICholeskyBIN  = FLAG_CHOLESKY_BIN
     integer :: ICholeskyOTF  = FLAG_CHOLESKY_OTF
     integer :: ICholeskyAccu = CHOL_ACCU_DEFAULT
     logical :: H0external = .false.
     ! System block Monomer (non-SAPT): A or B with a dimer xyz block makes
     ! the other monomer's atoms ghosts in GEOM_init (counterpoise monomer)
     integer :: Monomer = DIMER_AB
     double precision :: DCholeskyThr = -1.e0
     double precision :: DTHCThr = -1.e0
     integer :: ITHCIO = THC_IO_NONE
     character(:), allocatable :: THCFile
     type(TBasisAssignment) :: BasisAssign

     integer :: IGridType = GRID_PARAMS_MEDIUM
     integer :: IUnits = UNITS_ANGSTROM
     integer :: InternalGrid = 0
     integer :: IH0Test   = FLAG_H0TEST
     integer :: ORBITAL_ORDERING = 0
     integer :: IFun      = 13 ! APSG
     integer :: IFunSR    = 0 
     integer :: IFunSRKer = 0
     integer :: IFunSR2   = 0 ! for POSTCAS
     integer :: ICorrMD   = 0 ! for SRAC0
     integer :: IFlFCorr  = 0 ! for SRAC0
     integer :: IDBBSC    = 0 ! for AC0
     integer :: IVEMB     = 0 ! for DMRG-in-DFT
     integer :: IMSAC     = 0 ! for MS-AC0
     logical :: FullA1    = .false.
     double precision :: Alpha = 0
     integer :: IModG   = 1
     integer :: NGOcc   = 0
     integer :: ILoc    = 1
     integer :: IFreeze = 0
     integer :: IAPSG   = 1 ! full APSG response
     integer :: ISERPA  = 0 ! ERPA response
     integer :: ITrpl   = 0
     integer :: ISAPT   = 0
     integer :: IUHF    = 0
     integer :: IUKS    = 0
     integer :: ISAPTOS = 0
     integer :: SaptLevel = 0
     integer :: ISHF      = 0
     character(:), allocatable :: JobTitle
     character(:), allocatable :: BasisSet,BasisSetPath
     integer :: JobType = 0
     integer :: MemVal  = 2
     integer :: MemType = 3
     ! initia.f
     integer :: IA        = 1
     integer :: ICASSCF   = 0
     integer :: IDMRG     = 0  
     ! interpa.f  
     integer :: IFlAC     = 0
     integer :: IFlSnd    = 0
     integer :: IFlAC0D   = 0
     integer :: IFlAC0DP  = 0
     integer :: IFlACFREQ = 0
     integer :: IFlACFREQNTH = 0
     integer :: IFlAC1FREQNTH = 0
     integer :: IFlRESPONSE = 0
     integer :: ISymmAC0D = 1
     integer :: IFlCore   = 1
     integer :: IFlFrag1  = 0
     integer :: IFl12     = 1
     ! sapt_main.f90
     integer :: IFlag0 = 0
     ! sapt_utils.f90
     integer :: DIISN  = 6
     integer :: DIISOn = 2
     integer :: Parser = PARSER_MH
     integer :: Algorithm = ALG_REGULAR
     integer :: Intformat = INT_DEFAULT
     integer :: ReaderType = -1
     integer :: Reader = -1
     integer :: Dispatch = DISPATCH_KP
     integer :: RDMType = 0

end type FlagsData

type InputData

     type(CalculationBlock) :: CalcParams
     type(TBasisAssignment) :: BasisAssign
     type(CholeskyBlock)    :: CholeskyParams
     type(SystemBlock),allocatable :: SystemInput(:)
     integer :: iflag = 0
     type(FlagsData) :: Flags 

end type InputData

type SaptData

  type(SystemBlock) :: monA,monB
     double precision  :: Vnn,elst,exchs2,e2ind,e2disp
     double precision  :: e1exch
     double precision  :: e2disp_sc,e2disp_sp
     double precision  :: e2ind_unc,e2disp_unc
     double precision  :: e2dispR_unc,e2dispR
     double precision  :: e2exdisp_unc,e2exdisp
     double precision  :: e2exdispR_unc,e2exdispR
     double precision  :: e2exind,e2exind_unc
     double precision  :: e2ind_a0,e2ind_a1,e2ind_a2
     double precision  :: e2disp_a0,e2disp_a1,e2disp_a2
     double precision  :: e2exd_a0,e2exd_a1,e2exd_a2
     double precision  :: e2exi_a0,e2exi_a1,e2exi_a2
     double precision  :: esapt2,esapt0
     double precision  :: e2dispinCAS
     double precision  :: exch_part(5)
     double precision,allocatable :: Wind(:),Wdisp(:)
     ! test Pmat
     double precision,allocatable :: CholVecs(:,:)
     ! Visualize
     double precision,allocatable :: Qmat(:,:),ALOC(:,:),BLOC(:,:)
     double precision,allocatable :: QelA(:),QelB(:)
     ! PySCF
     double precision,allocatable :: TwoEl(:)
     double precision,allocatable :: TwoEl4(:,:,:,:)

     integer :: InterfaceType = INTER_TYPE_DAL
     integer :: SaptLevel = SAPTLEVEL2
     integer :: SaptExch  = 0
     integer :: CmatSolver = CMAT_SOLVER_DIIS
     integer :: InternalGrid = 0 
     integer :: NAO
     integer :: NCholesky
     integer :: NGrid
     integer :: Max_Cn = 8
     integer :: ic6 = 0
     integer :: iPINO=-1
     integer :: IPrint = 1000
     logical :: iCpld  = .true.
     logical :: Cubic  = .false.
     logical :: CAlpha = .false.
     logical :: Visual  = .false.
     ! MH : add keyword!
     logical :: SemiCoupled = .false.
     logical :: Wexcit  = .false.
     logical :: noE2exi = .true.
     logical :: EnChck  = .true., HFCheck=.true.
     logical :: doRSH   = .false., SameOm = .true.
     logical :: reduceV = .false.

end type SaptData

type SaptDIIS
     integer :: DIISN  = 6
     integer :: DIISOn = 2
     integer :: maxIter = 20
     double precision :: Thresh=1d-3
end type

contains 

function iaddr(IAddr1,IAddr2,IAddr3,IAddr4) result(NAddr3)
! POINTER FOR TWO-ELECTRON INTEGRALS
 implicit none
! parameter(Zero=0.0D0,One=1.0D0,Two=2.0D0)
 integer    :: IAddr1, IAddr2, IAddr3, IAddr4
 integer(8) :: IAddr12, IAddr34
 integer(8) :: NAddr3

! CHANGE THE ORDER IF NECESSARY

 IAddr12 = Max(IAddr1,IAddr2)*(Max(IAddr1,IAddr2)-1)/2 + &
          Min(IAddr2,IAddr1)
 IAddr34 = Max(IAddr3,IAddr4)*(Max(IAddr3,IAddr4)-1)/2 + &
          Min(IAddr3,IAddr4)

! GET THE POSITION OF THE ELEMEMT (12|34)

 NAddr3 = Max(IAddr12,IAddr34)*(Max(IAddr12,IAddr34)-1)/2 + &
          Min(IAddr12,IAddr34)

end function iaddr

end module types
