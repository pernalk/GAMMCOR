module inputfill

use types
use print_units

implicit none

contains

subroutine read_Input(Input)
implicit none

type(InputData) :: Input
integer :: ArgLen

 if (command_argument_count() >= 1) then
    call get_command_argument(1, length=ArgLen)
    allocate(character(ArgLen) :: InputPath)
    call get_command_argument(1, InputPath)
 else
    InputPath = "./input.inp"
 end if
 call sapt_scan_inputfile(InputPath, Input%CalcParams)
 call init_Input(InputPath, Input)
 call read_inputfile(InputPath, Input)

 call check_Input(Input)
 call print_Input(Input)

end subroutine read_Input

subroutine init_Input(filename,Input)
implicit none
character(len=*), intent(in) :: filename
type(InputData), intent(inout) :: Input
logical :: EndOfFile
integer :: u
character(:), allocatable :: line
integer :: isys
integer :: current_block
integer, parameter :: block_none    = 0
integer, parameter :: block_system  = 2
integer :: imon

 imon = Input%CalcParams%imon

 !write(LOUT,'(1x,a,i2,1x,a)') 'CHECK: Allocated', imon, 'monomers!'
 allocate(Input%SystemInput(imon))

 open(newunit=u, file=filename, status="old", &
         access="sequential", position="rewind")

 ! check monomers
 select case(Input%CalcParams%JobType)
 ! SAPT and SAPT-OS case
 case(5,21)

    current_block = block_none
    isys = 0
    lines: do

             call io_text_readline(line, u, EndOfFile)

             if (EndOfFile) then
                 exit lines
             end if
             if (isblank(line) .or. iscomment(line)) then
                 cycle lines
             end if

             select case (uppercase(line))
             case("SYSTEM")
                current_block = block_system
                cycle lines
             end select

             if(current_block==block_system) then
                call read_sapt_mon(Input,line,isys)
             endif

    enddo lines

    ! check two monomers
    if(isys==1) then
       write(LOUT,'(1x,a)') 'ERROR! DEFINE TWO MONOMERS FOR SAPT!'
       stop
    endif

    ! check different monomers
    associate( monA => Input%SystemInput(1)%Monomer, &
               monB => Input%SystemInput(2)%Monomer )
      if(monA==monB) then
         write(LOUT,'(1x,a)') "ERROR! TWO MONOMERS TYPE "&
                     & // trim(PossibleMonomers(monA)) //" DEFINED&
                     & FOR SAPT!"
         stop
      endif
    end associate

 case default

    current_block = block_none
    isys = 0
    lines2: do

             call io_text_readline(line, u, EndOfFile)

             if (EndOfFile) then
                 exit lines2
             end if
             if (isblank(line) .or. iscomment(line)) then
                 cycle lines2
             end if
             !
             select case (uppercase(line))
             case("SYSTEM")
                current_block = block_system
                isys = isys + 1
                cycle lines2
             end select

    enddo lines2

    if(isys>1) then
       write(LOUT,'(1x,a)') "ERROR! TOO MANY SYSTEM BLOCKS!"
       write(LOUT,'(1x,a)') "ERROR! TOO MANY SYSTEM BLOCKS ???!"
       stop
    endif

 end select

 close(u)

end subroutine init_Input

subroutine read_inputfile(filename, Input)
implicit none
character(len=*), intent(in)   :: filename
type(InputData), intent(inout) :: Input

logical :: EndOfFile
integer :: u
integer :: isys, iflag
integer :: current_block
integer, parameter        :: block_none        = 0
integer, parameter        :: block_calculation = 1
integer, parameter        :: block_system      = 2
integer, parameter        :: block_flags       = 3
integer, parameter        :: block_cholesky    = 4
integer, parameter        :: block_basis       = 5
character(:), allocatable :: line

 open(newunit=u, file=filename, status="old", &
       access="sequential", position="rewind")
 !
 ! Loop goes over all all lines of the input file
 !
 isys  = 0
 current_block = block_none
 lines: do
       call io_text_readline(line, u, EndOfFile)

       if (EndOfFile) then
             exit lines
       end if
       !
       ! Check if the current line is blank or is a comment
       !
       if (isblank(line) .or. iscomment(line)) then
             cycle lines
       end if
       !
       ! Check if the current line is a block start/block end
       !
       select case (uppercase(line))
       case ("SYSTEM")
             isys = isys + 1
             current_block = block_system
             cycle lines

       case ("CALCULATION")
             current_block = block_calculation
             cycle lines

       case ("CHOLESKYBLOCK")
             current_block = block_cholesky
             cycle lines

       case ("BASISASSIGNEMENT", "BASISASSIGN")
             current_block = block_basis
             cycle lines

       case ("FLAGS")
             Input%iflag = Input%iflag + 1
             current_block = block_flags
             cycle lines

       case("XYZ")
             current_block = block_none
             cycle lines

       case ("END")
             current_block = block_none
             cycle lines
       case default
             if (index(uppercase(line), "BASISASS") == 1) then
                   current_block = block_basis
                   cycle lines
             endif             

       end select

       if (current_block == block_system) then
             call read_block_system(Input%SystemInput(isys), line)
       else if (current_block == block_calculation) then
             call read_block_calculation(Input%CalcParams, line)
             if (allocated(Input%CalcParams%BasisSetPath)) then
                   call Input%BasisAssign%set_library_dir(Input%CalcParams%BasisSetPath)
             end if
       else if (current_block == block_cholesky) then
             call read_block_cholesky(Input%CholeskyParams, line)
       else if (current_block == block_flags) then
             call read_block_flags(Input%Flags, line)
       else if (current_block == block_basis) then
             call read_block_basis(Input%BasisAssign, line, Input%CalcParams%BasisSetPath)
       end if
       
 end do lines

end subroutine read_inputfile

subroutine sapt_scan_inputfile(filename, CalcParams)
! SEARCH INPUT FOR SAPT KEYWORD
implicit none
character(len=*), intent(in)        :: filename
type(CalculationBlock), intent(out) :: CalcParams

integer :: u
integer :: isys
integer :: current_block
integer, parameter :: block_none        = 0
integer, parameter :: block_calculation = 1
integer, parameter :: block_system      = 2
logical            :: EndOfFile
character(:), allocatable :: line

open(newunit=u, file=filename, status="old", &
      access="sequential", position="rewind")
!
! Loop goes over all all lines of the input file
!
 current_block = block_none
 lines: do

          call io_text_readline(line, u, EndOfFile)

          if (EndOfFile) then
              exit lines
          end if
          !
          ! Check if the current line is blank or is a comment
          !
          if (isblank(line) .or. iscomment(line)) then
              cycle lines
          end if
          !
          ! Check for SAPT keyword in input
          !
          select case (uppercase(line))
          case ("CALCULATION")
             current_block = block_calculation
             cycle lines

          end select

          if(current_block==block_calculation) then
             call read_sapt_val(CalcParams, line)
          endif

 enddo lines
close(u)

end subroutine sapt_scan_inputfile

subroutine read_block_basis(BasisAssign, line, BasisPath)
  use string
  use display, only: msg, MSG_ERROR
  type(TBasisAssignment) :: BasisAssign
  character(*), intent(in)   ::line
  character(:), allocatable, intent(in) :: BasisPath
  character(:), allocatable :: formatted_line
  character(:), allocatable :: key, val

  call split(line, key, val)
  if (allocated(BasisPath)) then
      call check_basis_assign_file(line, val, BasisPath)
      formatted_line = key // " file " // BasisPath // "/" // val
      call BasisAssign%read_line(formatted_line)
  else
      call msg("BasisPath is undefined in the BasisAssignement block line: " &
            // trim(adjustl(line)), MSG_ERROR)
      call msg("BasisPath has to be given in the Calculation block, &
            &which has to precede the BasisAssignement block", MSG_ERROR)
      error stop
  end if

end subroutine read_block_basis

subroutine check_basis_assign_file(line, val, BasisPath)
!
! Verify that the basis set file requested in a BasisAssignement line
! is really present in BasisPath.
!
use string
use display, only: msg, MSG_ERROR
implicit none
character(*), intent(in)              :: line
character(:), allocatable, intent(in) :: val
character(*), intent(in)              :: BasisPath

character(:), allocatable :: FullPath, Suggestion
logical :: FileExists

 if(.not.allocated(val)) return
 if(len_trim(val)==0) then
    call msg("No basis set file given in the BasisAssignement block line: " &
          // trim(adjustl(line)), MSG_ERROR)
    call msg("Expected format: <selector> <basis set file>, e.g. * cc-pvdz.txt", &
          MSG_ERROR)
    error stop
 endif

 if(endswith(trim(BasisPath),"/")) then
    FullPath = trim(BasisPath) // trim(adjustl(val))
 else
    FullPath = trim(BasisPath) // "/" // trim(adjustl(val))
 endif
 inquire(file=FullPath, exist=FileExists)
 if(FileExists) return

 call basis_file_suggestion(BasisPath, trim(adjustl(val)), Suggestion)

 call msg("Basis set coefficients file  &
       &is inaccessible: " // FullPath, MSG_ERROR)
 call msg("Offending line in the BasisAssignement block: " &
       // trim(adjustl(line)), MSG_ERROR)
 if(len(Suggestion)>0) then
    call msg("Did you mean: " // Suggestion, MSG_ERROR)
 else
    call msg("Check the contents of BasisPath: " // trim(BasisPath), MSG_ERROR)
 endif
 error stop

end subroutine check_basis_assign_file

subroutine basis_file_suggestion(BasisPath, Name, Suggestion)
!
! Look for the file name the user most likely meant to write:
! the same name with one of the usual extensions and/or in lower case.
! An empty string is returned if nothing similar is found in BasisPath.
!
use string
implicit none
character(*), intent(in)               :: BasisPath, Name
character(:), allocatable, intent(out) :: Suggestion

integer :: i, j
character(5) :: Ext(4) = [character(5) :: '', '.txt', '.nw', '.gbs']
character(:), allocatable :: Base, Cand
logical :: FileExists

 Suggestion = ''
 do j=1,2
    if(j==1) then
       Base = Name
    else
       Base = lowercase(Name)
    endif
    do i=1,size(Ext)
       Cand = Base // trim(Ext(i))
       if(Cand==Name) cycle
       inquire(file=trim(BasisPath)//"/"//Cand, exist=FileExists)
       if(FileExists) then
          Suggestion = Cand
          return
       endif
    enddo
 enddo

end subroutine basis_file_suggestion


subroutine read_block_cholesky(CholeskyParams, line)
      type(CholeskyBlock), intent(inout) :: CholeskyParams
      character(*), intent(in) :: line

      character(:), allocatable :: key, val

      call split(line, key, val)
      select case (uppercase(key))

      case ("CHOLESKY")
           if (uppercase(val) == "BINARY".or. &
               uppercase(val) == "BIN"   .or. &
               uppercase(val) == "B") then
              CholeskyParams%Cholesky    = 1
              CholeskyParams%CholeskyBIN = 1
              CholeskyParams%CholeskyOTF = 0
           elseif (uppercase(val) == "ON-THE-FLY".or. &
                   uppercase(val) == "OTF"   .or. &
                   uppercase(val) == "O") then
              CholeskyParams%Cholesky    = 1
              CholeskyParams%CholeskyBIN = 0
              CholeskyParams%CholeskyOTF = 1
           elseif (uppercase(val) == "THC".or. &
                   uppercase(val) == "TENSORHYPERCONTRACTION") then
              CholeskyParams%CholeskyTHC = 1
              CholeskyParams%Cholesky    = 1 ! for testing
              CholeskyParams%CholeskyBIN = 0 ! for testing
              CholeskyParams%CholeskyOTF = 0 ! for testing
           else
              stop "Unknown keyword for Cholesky!"
           endif

      case ("ACCURACY","CHOL_ACCU","CHOL_ACCURACY","CHOLESKY_ACCU","CHOLESKY_ACCURACY")
           if (uppercase(val) == "DEFAULT" .or. &
               uppercase(val) == "D" ) then
              CholeskyParams%CholeskyAccu = CHOL_ACCU_DEFAULT
           elseif (uppercase(val) == "TIGHT" .or. &
                   uppercase(val) == "T" ) then
              CholeskyParams%CholeskyAccu = CHOL_ACCU_TIGHT
           elseif (uppercase(val) == "LUDICROUS" .or. &
                   uppercase(val) == "L" ) then
                 CholeskyParams%CholeskyAccu = CHOL_ACCU_LUDICROUS
           elseif (uppercase(val) == "DEBUG" .or. &
                 uppercase(val) == "D" ) then
                 CholeskyParams%CholeskyAccu = CHOL_ACCU_DEBUG
           endif
      case ("CHOLTHR","CHOLTHRESHOLD","CHOLESKYTHR","CHOLESKYTHRESHOLD")
            read(val, *) CholeskyParams%CholeskyThr
      case ("THCTHR","THCTHRESHOLD")
            read(val, *) CholeskyParams%THCThr

      case ("THCDUMP","THCLOAD")
           if (uppercase(key) == "THCDUMP") then
              if (CholeskyParams%THCIO == THC_IO_LOAD) &
                 stop "THCDump and THCLoad cannot be used together!"
              CholeskyParams%THCIO = THC_IO_DUMP
           else
              if (CholeskyParams%THCIO == THC_IO_DUMP) &
                 stop "THCDump and THCLoad cannot be used together!"
              CholeskyParams%THCIO = THC_IO_LOAD
           endif
           if (len_trim(val) == 0) then
              CholeskyParams%THCFile = "thc.h5"
           else
              CholeskyParams%THCFile = trim(val)
           endif

      case ("H0TEST")
           if (uppercase(val) == ".FALSE.".or. &
               uppercase(val) == "FALSE".or.   &
               uppercase(val) == "F") then
               CholeskyParams%H0test = 0
         endif
   case ("H0EXTERNAL")
         if (uppercase(val) == ".TRUE.".or. &
               uppercase(val) == "TRUE".or.   &
               uppercase(val) == "T") then
               CholeskyParams%H0external = .true.
         endif


      end select

end subroutine read_block_cholesky

subroutine read_block_calculation(CalcParams, line)
      type(CalculationBlock), intent(inout) :: CalcParams
      character(*), intent(in) :: line

      character(:), allocatable :: key, val

      call split(line, key, val)
      select case (uppercase(key))

      case ("INTERFACE")
           if (uppercase(val) == "DALTON") then
               CalcParams%InterfaceType = INTER_TYPE_DAL
           elseif (uppercase(val) == "MOLPRO") then
               CalcParams%InterfaceType = INTER_TYPE_MOL
               CalcParams%RDMSource = INTER_TYPE_MOL
           elseif (uppercase(val) == "OWN".or.&
                   uppercase(val) == "NONE") then
               CalcParams%InterfaceType = INTER_TYPE_OWN
           elseif (uppercase(val) == "ORCA") then
               CalcParams%InterfaceType = INTER_TYPE_ORCA
               CalcParams%RDMSource = INTER_TYPE_ORCA
               CalcParams%RDMType   = RDM_TYPE_DMRG
         elseif (uppercase(val) == "PYSCF")then
               CalcParams%InterfaceType = INTER_TYPE_PYSCF
               CalcParams%RDMSource = INTER_TYPE_PYSCF
         elseif (uppercase(val) == "CHRONUSQ")then
               CalcParams%InterfaceType = INTER_TYPE_CHRONUSQ
           endif

      case ("JOBTYPE")
           if (uppercase(val) == "AC" ) then
               CalcParams%JobType = JOB_TYPE_AC
           elseif (uppercase(val) == "AC0" ) then
               CalcParams%JobType = JOB_TYPE_AC0
           elseif (uppercase(val) == "ERPA" ) then
               CalcParams%JobType = JOB_TYPE_ERPA
           elseif (uppercase(val) == "AC1" ) then
               CalcParams%JobType = JOB_TYPE_ERPA
           elseif (uppercase(val) == "EERPA".or. &
                   uppercase(val) == "ERPA-2") then
               CalcParams%JobType = JOB_TYPE_EERPA
           elseif (uppercase(val) == "EERPA-OLD".or. &
                   uppercase(val) == "ERPA-1") then
               CalcParams%JobType = JOB_TYPE_EERPA_OLD
           elseif (uppercase(val) == "SAPT" ) then
               CalcParams%JobType = JOB_TYPE_SAPT
           elseif (uppercase(val) == "PDFT" ) then
               CalcParams%JobType = JOB_TYPE_PDFT
           elseif (uppercase(val) == "CASPIDFT" ) then
               CalcParams%JobType = JOB_TYPE_CASPIDFT
           elseif (uppercase(val) == "CASPIDFTOPT" ) then
               CalcParams%JobType = JOB_TYPE_CASPIDFTOPT
           elseif (uppercase(val) == "AC0D" ) then
               CalcParams%JobType = JOB_TYPE_AC0D
           elseif (uppercase(val) == "AC0DNOSYMM" ) then
               CalcParams%JobType = JOB_TYPE_AC0DNOSYMM
           elseif (uppercase(val) == "AC0DP" ) then
               CalcParams%JobType = JOB_TYPE_AC0DP
           elseif (uppercase(val) == "ACFREQ" ) then
               CalcParams%JobType = JOB_TYPE_ACFREQ
           elseif (uppercase(val) == "ACFREQNTH" ) then
               CalcParams%JobType = JOB_TYPE_ACFREQNTH
           elseif (uppercase(val) == "AC1FREQNTH" ) then
               CalcParams%JobType = JOB_TYPE_AC1FREQNTH
           elseif (uppercase(val) == "RESPONSE" ) then
               CalcParams%JobType = JOB_TYPE_RESPONSE
           elseif (uppercase(val) == "NLOCCORR" ) then
               CalcParams%JobType = JOB_TYPE_NLOCCORR
           elseif (uppercase(val) == "SRAC0" ) then
                 CalcParams%JobType = JOB_TYPE_SRAC0
           elseif (uppercase(val) == "MP2" ) then
                 CalcParams%JobType = JOB_TYPE_MP2
           elseif (uppercase(val) == "TDDFT" ) then
                 CalcParams%JobType = JOB_TYPE_TDDFT
           elseif (uppercase(val) == "SAPT-OS" .or. &
                   uppercase(val) == "SAPTOS") then
               CalcParams%JobType = JOB_TYPE_SAPTOS
           elseif (uppercase(val) == "MSAC0" .or. &
                   uppercase(val) == "MS-AC0") then
               CalcParams%JobType = JOB_TYPE_MSAC0
           elseif (uppercase(val) == "SAMSAC0" .or. &
                   uppercase(val) == "SA-MS-AC0" .or. &
                   uppercase(val) == "SA_MS_AC0") then
               CalcParams%JobType = JOB_TYPE_SAMSAC0
           elseif (uppercase(val) == "PPERPA" ) then
                 CalcParams%JobType = JOB_TYPE_PPERPA
           elseif (uppercase(val) == "AC0PP" ) then
                 CalcParams%JobType = JOB_TYPE_AC0PP
           elseif (uppercase(val) == "ACPP" ) then
                 CalcParams%JobType = JOB_TYPE_ACPP
           elseif (uppercase(val) == "PPERPADMP" ) then
                 CalcParams%JobType = JOB_TYPE_PPERPA_RDMDUMP
           elseif (uppercase(val) == "DUCC" ) then
                 CalcParams%JobType = JOB_TYPE_DUCC
           elseif (uppercase(val) == "HHERPADMP" ) then
                 CalcParams%JobType = JOB_TYPE_HHERPA_RDMDUMP
           elseif (uppercase(val) == "AC_REL" ) then
                 CalcParams%JobType = JOB_TYPE_AC_REL
           elseif (uppercase(val) == "AC0_REL" ) then
                 CalcParams%JobType = JOB_TYPE_AC0_REL                 
           endif

     !case ("FRAGMENTS")
     !     if (uppercase(val) == ".TRUE.".or. &
     !         uppercase(val) == "TRUE".or.   &
     !         uppercase(val) == "T") then
     !         CalcParams%Fragments = 1
     !     endif

      case ("CORE")
         read(val, *) CalcParams%Core

      case ("NBASIS")
         read(val, *) CalcParams%NBasis

      case ("RDMTYPE")
           if (uppercase(val) == "GVB") then
              CalcParams%RDMType = RDM_TYPE_GVB
           elseif (uppercase(val) == "APSG" ) then
              CalcParams%RDMType = RDM_TYPE_APSG
           elseif (uppercase(val) == "CASSCF".or.&
                 & uppercase(val) == "CAS") then
              CalcParams%RDMType = RDM_TYPE_CAS
           elseif (uppercase(val) == "HF".or.    &
                 & uppercase(val) == "HFOCK".or. &
                 & uppercase(val) == "HARTREE-FOCK") then
              CalcParams%RDMType = RDM_TYPE_HF
           elseif (uppercase(val) == "DMRG" ) then
              CalcParams%RDMType = RDM_TYPE_DMRG
           elseif (uppercase(val) == "UKS" ) then
              CalcParams%RDMType = RDM_TYPE_UKS
           elseif (uppercase(val) == "UHF" ) then
                 CalcParams%RDMType = RDM_TYPE_UHF
           elseif (uppercase(val) == "RKS" ) then
              CalcParams%RDMType = RDM_TYPE_RKS                 
           endif

      case ("UNITS")
         if (uppercase(val) == "BOHR" .or. &
             uppercase(val) == "AU") then
             CalcParams%Units = UNITS_BOHR
         elseif (uppercase(val) == "ANGSTROM") then
             CalcParams%Units = UNITS_ANGSTROM
         endif

      case ("TWOMOINT")
         if(uppercase(val) == "FULL".or. &
            uppercase(val) == "FFFF") then

            CalcParams%TwoMoInt = TWOMO_FFFF

         elseif(uppercase(val) == 'FOFO') then

            CalcParams%TwoMoInt = TWOMO_FOFO

         elseif(uppercase(val) == 'INCORE'.or. &
                uppercase(val) == 'IN-CORE') then

               CalcParams%TwoMoInt = TWOMO_INCORE
         endif
      case ("PARSER")
            if(uppercase(val) == 'AT') then
                  ! Default parser is PARSER_MH
               CalcParams%Parser = PARSER_AT
         end if

   case ("ALGORITHM", "ALG")
         if(uppercase(val) == 'SPINRES')then
               ! default ALG_REGULAR
               ! this is keyword for developer AT
               CalcParams%Algorithm = ALG_SPINRES
         else if(uppercase(val) == 'PPSIMPLE')then
               ! default ALG_REGULAR
               ! this is keyword for developer AT
               CalcParams%Algorithm = ALG_PPSIMPLE
         else if(uppercase(val) == 'THC')then
               ! with TwoMoInt INCORE and JobType AC0/MSAC0/SAMSAC0: the ph-AC0 THC
               ! code run on the exact PySCF integrals (debug route)
               CalcParams%Algorithm = ALG_THC
         else
               write(LOUT,'(1x,a,a)') 'ERROR! UNKNOWN Algorithm: ', trim(val)
               stop
         end if

   case ("INTFORMAT")
         if(uppercase(val) == 'FCIDUMP')then
               ! default is just INT_DEFAULT = 0
               ! the format file is figured out in reading interface
               ! this is keyword for developer AT
               CalcParams%Intformat = INT_FCIDUMP
         end if

   case ("REDVIRT")
         if (uppercase(val) == ".TRUE.".or. &
               uppercase(val) == "TRUE".or.   &
               uppercase(val) == "T") then
               CalcParams%RedVirt = 1
         endif

   case ("ORBRELAX")
         if (uppercase(val) == ".FALSE.".or. &
               uppercase(val) == "FALSE".or.   &
               uppercase(val) == "F") then
               CalcParams%OrbRelax = 0
         endif
           
      case ("ORBINCL", "ORBINCLUDE")
           if (uppercase(val) == ".TRUE.".or. &
               uppercase(val) == "TRUE".or.   &
               uppercase(val) == "T") then
               CalcParams%OrbIncl = 1
           endif

      case ("RDM2APP")
           if (uppercase(val) == "HF".or. &
               uppercase(val) == "HARTREE-FOCK") then
               CalcParams%Rdm2Type = 0
           elseif (uppercase(val) == "BB".or. &
               uppercase(val) == "DMFT") then
               CalcParams%Rdm2Type = 1
           elseif (uppercase(val) == "BBFULL".or. &
               uppercase(val) == "DMFTFULL") then
               CalcParams%Rdm2Type = 11
           endif

      case ("CORRFUNCTION","CORRFUN","FCORR") ! option for SRAC0 (AC0+E_cmd^sr)
           if (uppercase(val) == "FCAS") then
               CalcParams%FunCorr = 0
           elseif (uppercase(val) == "FCORR".or. &
               uppercase(val) == "FAC0") then
               CalcParams%FunCorr = 1
           endif

      case ("CBS") ! CBS correction
           ! = 1 , DBBSC correction (E. Giner, et al, 2018)
           ! = 2 , CBS[H] (K. Pernal and friends, 2025)
           if (uppercase(val) == "1" .or.&
               uppercase(val) == "DBBSC") then
               CalcParams%DBBSC = 1
           elseif (uppercase(val) == "2" .or.&
               uppercase(val) == "H" .or.&
               uppercase(val) == "CBS[H]" ) then
               CalcParams%DBBSC = 2
           endif

      case ("DMRG-IN-DFT","EMBEDDING") ! DMRG-in-DFT embedding
           if (uppercase(val) == ".TRUE.".or. &
               uppercase(val) == "TRUE".or.   &
               uppercase(val) == "T") then
               CalcParams%IVEMB = 1
           endif

      ! here not sure
      case ("RESPONSE")
           if (uppercase(val) == "ERPA-APSG".or.&
               uppercase(val) == "ERPA") then
               CalcParams%Response = RESP_ERPA
           elseif (uppercase(val) == "TD-APSG".or.&
                   uppercase(val) == "FULL") then
               CalcParams%Response = RESP_APSG
           elseif (uppercase(val) == "TD-KS".or.&
                   uppercase(val) == "DFT") then
               CalcParams%Response = RESP_DFT
           endif

       case ("TRIPLET")
            if (uppercase(val) == "TRUE".or.  &
                uppercase(val) == ".TRUE.".or.&
                uppercase(val) == "T") then
               CalcParams%Triplet = .TRUE.
            endif

      case ("DFUNC")
           if (uppercase(val) == "SRLDA".or.&
               uppercase(val) == "SR-LDA") then
               CalcParams%DFApp = DF_SRLDA
           elseif (uppercase(val) == "SRPBE".or.&
                   uppercase(val) == "SR-PBE") then
               CalcParams%DFApp = DF_SRPBE
           elseif (uppercase(val) == "PBE") then
               CalcParams%DFApp = DF_PBE
           endif

      case ("KERNEL")
           read(val,*) CalcParams%Kernel

      case ("GRIDTYPE", "GRID")
           CalcParams%DeclareGrid = .true.
           if (uppercase(val) == "SG1") then
              CalcParams%GridType = GRID_PARAMS_SG1
           elseif (uppercase(val) == "MEDIUM") then
              CalcParams%GridType = GRID_PARAMS_MEDIUM
           elseif (uppercase(val) == "FINE") then
              CalcParams%GridType = GRID_PARAMS_FINE
           elseif (uppercase(val) == "XFINE") then
              CalcParams%GridType = GRID_PARAMS_XFINE
           elseif (uppercase(val) == "MOLPRO") then
              CalcParams%GridType = GRID_PARAMS_MOLPRO
           elseif (uppercase(val) == "DALTON") then
              CalcParams%GridType = GRID_PARAMS_DALTON
           endif

      case ("RDMSOURCE")
           if (uppercase(val) == "DALTON") then
              CalcParams%RDMSource = INTER_TYPE_DAL
           elseif (uppercase(val) == "OWN" ) then
                 CalcParams%RDMSource = INTER_TYPE_OWN
           elseif (uppercase(val) == "PYSCF" ) then
                 CalcParams%RDMSource = INTER_TYPE_PYSCF
           endif

      case ("SYMMETRY")
           if (uppercase(val) == "NOSYM") then
              CalcParams%SymType = TYPE_NO_SYM
           elseif (uppercase(val) == "SYM" ) then
              CalcParams%SymType = TYPE_SYM
           endif

      case ("POSTCAS")
           read(val,*) CalcParams%PostCAS

      case ("FULLA1", "FULL_A1")
           ! INCORE AC0CAS: build the full A^(1) and symmetrize it (default FALSE:
           ! lower triangle copied, as in Molpro-interface INCORE)
           if (uppercase(val) == ".TRUE." .or. uppercase(val) == "TRUE" .or. &
               uppercase(val) == "T") then
              CalcParams%FullA1 = .true.
           elseif (uppercase(val) == ".FALSE." .or. uppercase(val) == "FALSE" .or. &
                   uppercase(val) == "F") then
              CalcParams%FullA1 = .false.
           else
              write(LOUT,'(1x,a)') 'ERROR! FullA1 takes TRUE or FALSE, got: '//trim(val)
              stop
           endif

      case ("AAMODES", "AA_MODES")
           ! MSAC0: aa modes with the transition 2-RDM (default FALSE)
           if (uppercase(val) == ".TRUE." .or. uppercase(val) == "TRUE" .or. &
               uppercase(val) == "T") then
              CalcParams%AAModes = .true.
           elseif (uppercase(val) == ".FALSE." .or. uppercase(val) == "FALSE" .or. &
                   uppercase(val) == "F") then
              CalcParams%AAModes = .false.
           else
              write(LOUT,'(1x,a)') 'ERROR! AAModes takes TRUE or FALSE, got: '//trim(val)
              stop
           endif

      case("MAX_CN")
            read(val,*) CalcParams%Max_Cn
      case("MAX_CNPP")
            read(val,*) CalcParams%Max_Cnpp
      case("BATCHDIM")
            read(val,*) CalcParams%BatchDim
      case("HTYPE")
            if (uppercase(val) == "DYALL")then
                  CalcParams%Htype = H_DYALL
            elseif (uppercase(val) == "D")then
                  CalcParams%Htype = H_DYALL
            elseif (uppercase(val) == "GPF")then
                  CalcParams%Htype = H_GPF
            elseif (uppercase(val) == "G")then
                  CalcParams%Htype = H_GPF
            end if
      case("FREQOM")
             call read_freqarray(val,CalcParams%FreqOm,CalcParams%NFreqOm,',')

      case ("CALPHA")
             read(val,*) CalcParams%CAlpha

      case ("CMATSOLVER")
           ! solver for C(omega) in E2disp(Cmat) with Cholesky vectors
           if (uppercase(val) == "DIIS") then
              CalcParams%CmatSolver = CMAT_SOLVER_DIIS
           elseif (uppercase(val) == "CHOL".or.&
                   uppercase(val) == "CHOLESKY") then
              CalcParams%CmatSolver = CMAT_SOLVER_CHOL
           elseif (uppercase(val) == "LU") then
              CalcParams%CmatSolver = CMAT_SOLVER_LU
           else
              write(LOUT,'(1x,a)') 'ERROR! Unknown CmatSolver: '//trim(val)
              write(LOUT,'(1x,a)') 'Available: DIIS (default), CHOL, LU'
              stop
           endif

      case ("SAPTLEVEL")
           if (uppercase(val) == "0".or.&
               uppercase(val) == "SAPT0") then
              CalcParams%SaptLevel = SAPTLEVEL0
           elseif (uppercase(val) == "1" ) then
              CalcParams%SaptLevel = SAPTLEVEL1
           elseif (uppercase(val) == "2".or.&
                   uppercase(val) == "SAPT2" ) then
              CalcParams%SaptLevel = SAPTLEVEL2
           elseif (uppercase(val) == "C6") then
              CalcParams%SaptLevel = SAPTLEVEL2
              CalcParams%vdWCoef = 1
           elseif (uppercase(val) == "DISP-CAS") then
              CalcParams%SaptLevel = 10
           elseif (uppercase(val) == "RS".or. &
                   uppercase(val) == "RSPT2") then
              CalcParams%SaptLevel = 999
           elseif (uppercase(val) == "RS+".or. &
                   uppercase(val) == "RSPT2+") then
              CalcParams%SaptLevel = 666
           endif

      case("SAPTEXCH")
           if (uppercase(val) == "DMFT") then
               CalcParams%SaptExch = 1
           endif

      case("VISUALIZE")
           if (uppercase(val) == "TRUE".or.  &
               uppercase(val) == ".TRUE.".or.&
               uppercase(val) == "T") then
               CalcParams%Visual = .TRUE.
           endif

      case("RESTART")
           if (uppercase(val) == "TRUE".or.  &
               uppercase(val) == ".TRUE.".or.&
               uppercase(val) == "T") then
               CalcParams%Restart = .TRUE.
           endif

      case ("RPATHRESH")
            read(val, *) CalcParams%RPAThresh

      case ("JOBTITLE")
            CalcParams%JobTitle = val

      case ("BASIS","BASISSET")
            CalcParams%BasisSet = val

      case ("BASISPATH")
            CalcParams%BasisSetPath = val

      case("MEMSORT")
            call read_memsrt(val,CalcParams%MemVal,CalcParams%MemType)

      case ("INTEGRALSFILEPATH")
            CalcParams%IntegralsFilePath = val

      case ("IPRINT")
            read(val,*) CalcParams%IPrint
      end select
end subroutine read_block_calculation

subroutine read_block_system(SystemParams, line)
implicit none
type(SystemBlock), intent(inout) :: SystemParams

character(*), intent(in)  :: line
character(:), allocatable :: key, val
character(:), allocatable :: first, last

 call split(line, key, val)
 select case (uppercase(key))
 case("STATE")
       SystemParams%DeclareSt = .true.
       call read_statearray(val,SystemParams%InSt,SystemParams%NStates,',')

 case("SPIN")
      SystemParams%DeclareSpin = .true.
      ! spin is kept in Molpro convention: 2*ms
      if(uppercase(val) == "SINGLET" .or. &
         uppercase(val)=="0") then
         SystemParams%ISpinMs2 = 0
      elseif(uppercase(val) == "DOUBLET" .or. &
             uppercase(val) == "1") then
         SystemParams%ISpinMs2 = 1
      elseif(uppercase(val) == "TRIPLET" .or. &
             uppercase(val) == "2") then
         SystemParams%ISpinMs2 = 2
      elseif(uppercase(val) == "QUARTET" .or. &
             uppercase(val) == "3") then
         SystemParams%ISpinMs2 = 3
      elseif(uppercase(val) == "QUINTET" .or. &
             uppercase(val) == "4") then
         SystemParams%ISpinMs2 = 4
      elseif(uppercase(val) == "SEXTET" .or. &
             uppercase(val) == "5") then
         SystemParams%ISpinMs2 = 5
      elseif(uppercase(val) == "SEPTET" .or. &
             uppercase(val) == "6") then
         SystemParams%ISpinMs2 = 6
      endif

 case("TRDM")
       SystemParams%DeclareTrSt = .true.
       call read_trstatearray(val,SystemParams%InTrSt,',')
! case ("STATE")
!      read(val, *) SystemParams%NoSt

 case ("MONOMER")
     if(uppercase(val)=="A") then
         SystemParams%Monomer = MONOMER_A
     elseif(uppercase(val)=="B") then
         SystemParams%Monomer = MONOMER_B
     elseif(uppercase(val)=="AB" .or. &
            uppercase(val)=="DIMER") then
         SystemParams%Monomer = DIMER_AB
     endif

 case ("NACTIVE")
       read(val, *) SystemParams%NAct
       SystemParams%NActFromRDM = .false.

 case ("CHARGE")
       read(val, *) SystemParams%Charge

 case ("ZNUCL")
       read(val, *) SystemParams%ZNucl

 case ("NATOMS")
       read(val, *) SystemParams%NCen

 case ("NCORE", "NCOREORB")
       read(val, *) SystemParams%NCoreOrb

 case ("NSTRONGLYOCCORB") ! for CBS[H]
       read(val, *) SystemParams%NStronglyOccOrb

 case ("NB_EMB","NELECBEMB")
       read(val, *) SystemParams%NElecBEmb

 case ("ACALPHA")
       read(val, *) SystemParams%ACAlpha

 case ("OMEGA")
       read(val, *) SystemParams%Omega

 case ("PERVIRT")
       read(val, *) SystemParams%PerVirt

 case ("EIGFCI")
       read(val, *) SystemParams%EigFCI

 case ("UATOMS")
       read(val, *) SystemParams%UCen
! maybe sth more fancy i.e. swapping monomers
      ! call get_ncen(val,SystemParams)
 case ("THRACT")
       read(val,*) SystemParams%ThrAct

 case ("THRSELACT")
       SystemParams%DeclareThrSelAct = .true.
       read(val,*) SystemParams%ThrSelAct

 case ("THRQVIRT")
       SystemParams%DeclareThrQVirt = .true.
       read(val,*) SystemParams%ThrQVirt

 case ("THRQINACT")
       SystemParams%DeclareThrQInact = .true.
       read(val,*) SystemParams%ThrQInact

 case ("THRPP")
       read(val,*) SystemParams%ThrPP

 case ("THRVIRT")
       read(val,*) SystemParams%ThrVirt

 case ("POSTCAS")
       read(val,*) SystemParams%PostCAS

 case ("TWOMOINT")

      SystemParams%DeclareTwoMo = .true.

      if(uppercase(val) == "FULL".or. &
         uppercase(val) == "FFFF") then

         SystemParams%TwoMoInt = TWOMO_FFFF

      elseif(uppercase(val) == 'FOFO') then

         SystemParams%TwoMoInt = TWOMO_FOFO

      elseif(uppercase(val) == 'INCORE'.or. &
             uppercase(val) == 'IN-CORE') then

            SystemParams%TwoMoInt = TWOMO_INCORE
      endif

 case ("ISHF")
       read(val,*) SystemParams%ISHF

 case ("CUBIC")
       read(val,*) SystemParams%Cubic

 case ("WEXCIT")
       read(val,*) SystemParams%Wexcit

 case ("NATORB")
       SystemParams%DeclareNatOrb = .true.
      if(uppercase(val) == "MOLPRO") then
         SystemParams%NatOrb = 1
      else
         stop "Unknown Natural Orbitals Source!" 
      endif

 end select
end subroutine read_block_system

subroutine read_block_flags(Flags, line)

type(FlagsData), intent(inout) :: Flags
character(*), intent(in)       :: line

character(:), allocatable :: key, val

      call split(line, key, val)
      select case (uppercase(key))

      case ("IDALTON")
         read(val, *) Flags%IDALTON

      case ("IRES")
         read(val, *) Flags%IRes

      case ("IAO")
         read(val, *) Flags%IAO

      case ("INO")
         read(val, *) Flags%INO

      case ("NOSYM")
         read(val, *) Flags%NoSym

      case ("IGVB")
         read(val, *) Flags%IGVB

      case ("IFUN")
         read(val, *) Flags%IFun

      case ("IFUNSR")
         read(val, *) Flags%IFunSR

      case ("IFUNSRKER")
         read(val, *) Flags%IFunSRKer

      case ("IMODG")
         read(val, *) Flags%IModG

      case ("NGOCC")
         read(val, *) Flags%NGOcc

      case ("ILOC")
         read(val, *) Flags%ILoc

      case ("IFREEZE")
         read(val, *) Flags%IFreeze

      case ("IAPSG")
         read(val, *) Flags%IAPSG

      case ("ISERPA")
         read(val, *) Flags%ISERPA

      case ("IA")
         read(val, *) Flags%IA

      case ("ICASSCF")
         read(val, *) Flags%ICASSCF

      case ("IDMRG")
         read(val, *) Flags%IDMRG

      case ("IFLAC")
         read(val, *) Flags%IFlAC

      case ("IFLSND")
         read(val, *) Flags%IFlSnd

      case ("IFLCORE")
         read(val, *) Flags%IFlCore

      case ("IFLFRAG")
         read(val, *) Flags%IFlFrag1

      case ("IFL12")
         read(val, *) Flags%IFl12

      end select

end subroutine read_block_flags

subroutine read_sapt_val(CalcParams, line)
implicit none

type(CalculationBlock), intent(inout) :: CalcParams
character(*), intent(in)  :: line
character(:), allocatable :: key, val

 call split(line, key, val)
 select case (uppercase(key))
  case ("JOBTYPE")
      if (uppercase(val) == "SAPT" ) then
          CalcParams%JobType = JOB_TYPE_SAPT
          CalcParams%imon = 2
      elseif (uppercase(val) == "SAPT-OS" ) then
          CalcParams%JobType = JOB_TYPE_SAPTOS
          CalcParams%imon = 2
      endif
 end select

end subroutine read_sapt_val

subroutine read_sapt_mon(Input, line, isys)
implicit none

type(InputData), intent(inout) :: Input
character(*), intent(in)       :: line
integer                        :: isys
character(:), allocatable      :: key, val

 call split(line, key, val)
 select case (uppercase(key))
  case ("MONOMER")
     isys = isys + 1
     if(uppercase(val)=="A") then
         Input%SystemInput(isys)%Monomer = MONOMER_A
     elseif(uppercase(val)=="B") then
         Input%SystemInput(isys)%Monomer = MONOMER_B
     endif
 end select

end subroutine read_sapt_mon

!subroutine get_ncen(val,System)
!
!type(SystemBlock) :: System
!character(*) :: val
!character(:), allocatable :: first, last
!integer :: ncen, AtBeg, AtEnd
!
!call split(val,first,last,":")
!read(first,*) AtBeg
!read(last,*) AtEnd
!ncen = abs(AtEnd - AtBeg) + 1
!System%NCen = ncen
!
!end subroutine get_ncen

subroutine check_Input(Input)
implicit none

type(InputData) :: Input
integer :: imon

 if(Input%iflag.gt.1) then
    write(LOUT,'(1x,a)') 'ERROR! PLACE ALL FLAGS IN ONE BLOCK!'
    stop
 endif

 if(Input%CalcParams%AAModes .and. &
    Input%CalcParams%JobType /= JOB_TYPE_MSAC0) then
    write(LOUT,'(1x,a)') 'ERROR! AAModes TRUE is an option of JobType MSAC0 only'
    write(LOUT,'(1x,a)') '       (SAMSAC0 always keeps the aa modes)'
    stop
 endif

 if(Input%CalcParams%Algorithm == ALG_THC) then
    if((Input%CalcParams%JobType /= JOB_TYPE_AC0 .and. &
        Input%CalcParams%JobType /= JOB_TYPE_MSAC0 .and. &
        Input%CalcParams%JobType /= JOB_TYPE_SAMSAC0) .or. &
        Input%CalcParams%TwoMoInt /= TWOMO_INCORE .or. &
        Input%CalcParams%InterfaceType /= INTER_TYPE_PYSCF) then
       write(LOUT,'(1x,a)') 'ERROR! Algorithm THC needs JobType AC0, MSAC0 or SAMSAC0,'
       write(LOUT,'(1x,a)') '       TwoMoInt INCORE and Interface PYSCF'
       stop
    endif
 endif

 if(Input%CholeskyParams%THCIO /= THC_IO_NONE .and. &
    Input%CholeskyParams%CholeskyTHC == 0) then
    write(LOUT,'(1x,a)') 'ERROR! THCDump/THCLoad need Cholesky THC in CholeskyBlock'
    stop
 endif

 if(Input%CalcParams%InterfaceType.ne.INTER_TYPE_DAL) then
    if(Input%CalcParams%NBasis==0) then
       !write(LOUT,'(1x,a)') 'FATAL ERROR: NBasis ENTRY MISSING'
       write(LOUT,'(1x,a)') 'NBasis WILL BE READ FROM MOLPRO or PYSCF or FCIDUMP'
       !stop
    endif
 elseif(Input%CalcParams%NBasis.lt.0) then
     write(LOUT,'(1x,a)') 'FATAL ERROR: INCORRECT ENTRY&
                 & NBasis IN THE INPUT FILE'
     write(LOUT, '(1x,a,3x,i3)') 'NBasis', Input%CalcParams%NBasis
     stop
 endif

 do imon=1,Input%CalcParams%imon
    associate(System => Input%SystemInput(imon))

      if(System%ZNucl==0) then
         write(LOUT,'(1x,a)') 'FATAL ERROR: Znucl ENTRY MISSING&
                    & OR ZERO!'
         stop
      elseif(System%ZNucl.lt.0) then
         write(LOUT,'(1x,a)') 'FATAL ERROR: INCORRECT ENTRY&
                     & ZNucl IN THE INPUT FILE'
         write(LOUT, '(1x,a,3x,i3)') 'ZNucl', System%ZNucl
         stop
      elseif(System%NCen==0.and.Input%CalcParams%imon.gt.1) then
         write(LOUT,'(1x,a)') 'FATAL ERROR: NAtoms ENTRY MISSING!&
                    & HAS TO BE GIVEN FOR SAPT!'
         write(LOUT, '(1x,a,3x,i3)') 'NCen', System%NCen
         stop
      endif

      if(System%UCen==0) then
        System%UCen = System%NCen
      elseif(System%UCen.lt.0) then
         write(LOUT,'(1x,a)') 'FATAL ERROR: UAtoms .LT. 0!'
         stop
      endif

      if(.not.System%DeclareSt) then
         allocate(System%InSt(2,1))
      endif
      !write(LOUT, '(1x,a,6x,a)') "Monomer: ", &
      !              PossibleMonomers(System%Monomer)
    end associate
 enddo

end subroutine check_Input

subroutine free_Input(Input)
implicit none
type(InputData) :: Input

deallocate(Input%SystemInput(1)%InSt)
deallocate(Input%SystemInput)

end subroutine free_Input

subroutine print_Input(Input)
!
! A highly imperfect subroutine for Input print
! should be replaced with sth smarter
!
use display, only: msg, MSG_WARNING
implicit none

type(InputData) :: Input
integer :: i,imon

write(LOUT,'()')
write(LOUT,'(1x,a)') 'INPUT '
write(LOUT,'(8a10)') ('**********',i=1,8)

associate( CalcParams => Input%CalcParams)
 ! CALCULATION BLOCK
       if(allocated(CalcParams%JobTitle)) then
    write(LOUT,' (1x,a,4x,a)') "JOB TITLE: ", &
                 CalcParams%JobTitle
 else
    write(LOUT,'(1x,a,4x,a)') "JOB TITLE: ", &
                 "EMPTY"
 endif

 if(allocated(CalcParams%BasisSet)) &
    write(LOUT,'(1x,a,4x,a)') "BASIS SET: ", &
                 CalcParams%BasisSet
 if(allocated(CalcParams%BasisSetPath)) &
    write(LOUT,'(1x,a,4x,a)') "BASIS PATH:", &
                 CalcParams%BasisSetPath
 if(Input%BasisAssign%Initialized.and.allocated(CalcParams%BasisSet)) &
    call msg("Warning: the BasisAssignement block overrides the Basis keyword &
          &from the Calculation block: " // trim(CalcParams%BasisSet) &
          // " is ignored", MSG_WARNING)
 write(LOUT,' (1x,a,4x,a)') "INTERFACE: ", &
              PossibleInterface(CalcParams%InterfaceType)
 if(CalcParams%Algorithm == ALG_THC) &
    write(LOUT,'(1x,a,4x,a)') "ALGORITHM: ", "THC, EXACT INTEGRALS"
 write(LOUT,' (1x,a,5x,a)') "JOB TYPE: ",  &
                      PossibleJobType(CalcParams%JOBtype)
 if (CalcParams%IVEMB==1) &
 write(LOUT, '(1x,a,2x,a)')"DMRG-in-DFT: ", ".TRUE."
 if (CalcParams%AAModes) &
 write(LOUT, '(1x,a,5x,a)')"AA MODES: ", ".TRUE. (with transition 2-RDM)"
 if (CalcParams%FullA1) &
 write(LOUT, '(1x,a,7x,a)')"FULL A1: ", ".TRUE. (INCORE AC0CAS: full A^(1), symmetrized)"
 write(LOUT,' (1x,a,5x,a)') "RDM TYPE: ",  &
              PossibleRDMType(CalcParams%RDMType)
 write(LOUT,' (1x,a,3x,a)') "RDM SOURCE: ",  &
              PossibleInterface(CalcParams%RDMSource)
 write(LOUT,' (1x,a,8x,a)') "UNITS: ",  &
              PossibleUnits(CalcParams%Units)
 if (CalcParams%DFApp>0) then
    write(LOUT,' (1x,a,5x,a)') "DFA TYPE: ",  &
                       PossibleDFAType(CalcParams%DFApp)
 endif
 if (CalcParams%DeclareGrid) then
    write(LOUT,'(1x,a,4x,a)') "GRID TYPE: ", &
                    PossibleGridType(CalcParams%GridType)
 endif
 if (allocated(CalcParams%IntegralsFilePath)) then
       write(*, *) "Ints file: ", CalcParams%IntegralsFilePath
 end if

associate( CholeskyParams => Input%CholeskyParams)
 ! CHOLESKY BLOCK
 if(CholeskyParams%Cholesky>0) then
    write(LOUT, '()')
    write(LOUT,' (1x,a,5x,a)') "CHOLESKY :",  &
                       ".TRUE."
    if(CholeskyParams%CholeskyBIN>0) then
       write(LOUT,'(1x,a,5x,a)') "ALGORITHM:", &
                       "BINARY"
    endif
    if(CholeskyParams%CholeskyOTF>0) then
       write(LOUT,'(1x,a,5x,a)') "ALGORITHM:", &
                       "ON-THE-FLY"
    endif
    write(LOUT,' (1x,a,a)') "CHOLESKY ACCU: ", &
               PossibleCholAccu(CholeskyParams%CholeskyAccu)
    if(CholeskyParams%THCIO == THC_IO_DUMP) &
       write(LOUT,'(1x,a,5x,a)') "THC DUMP:", CholeskyParams%THCFile
    if(CholeskyParams%THCIO == THC_IO_LOAD) &
       write(LOUT,'(1x,a,5x,a)') "THC LOAD:", CholeskyParams%THCFile
 endif
end associate

 ! SYSTEM BLOCK(S)
 do imon=1,CalcParams%imon
    associate(System => Input%SystemInput(imon))
      write(LOUT, '()')
      write(LOUT, '(1x,a,6x,a)') "MONOMER: ", &
                    PossibleMonomers(System%Monomer)
      write(LOUT, '(1x,a,6x,i3)') "ZNUCL: ", System%ZNucl
      write(LOUT, '(1x,a,5x,i3)') "CHARGE: ", System%Charge
      if(System%NCen.gt.0) then
         write(LOUT, '(1x,a,i2)') "NO. OF ATOMS: ", System%NCen
      endif
      if(System%UCen.gt.0) then
         write(LOUT, '(1x,a,i2)') "NO. OF SYM. EQUIV. ATOMS: ", System%UCen
      endif
      if(System%DeclareThrSelAct) then
         write(LOUT, '(1x,a,e13.6)') "THRESHOLD SELECT ACTIVE  : ", System%ThrSelAct
      endif
      if(System%DeclareThrQVirt) then
         write(LOUT, '(1x,a,e13.6)') "THRESHOLD QUASI-VIRTUAL  : ", System%ThrQVirt
      endif
      if(System%DeclareThrQInact) then
         write(LOUT, '(1x,a,e13.6)') "THRESHOLD QUASI-INACTIVE : ", System%ThrQInact
      endif
      if(System%ISHF) then
         write(LOUT, '(1x,a,l2)') "HARTREE-FOCK: ", System%ISHF
      endif

    end associate
 enddo

end associate

! FLAGS BLOCK
 if(Input%iflag==1) then
    write(LOUT, '()')
    write(LOUT, '(1x,a,6x,i3)') "IDALTON ", &
                 (Input%Flags%IDALTON)
     write(LOUT, '(1x,a,6x,i3)') "IRes    ", &
                 (Input%Flags%IRes)
     write(LOUT, '(1x,a,6x,i3)') "IAO     ", &
                 (Input%Flags%IAO)
     write(LOUT, '(1x,a,6x,i3)') "INO     ", &
                 (Input%Flags%INO)
     write(LOUT, '(1x,a,6x,i3)') "NoSym   ", &
                 (Input%Flags%NoSym)
     write(LOUT, '(1x,a,6x,i3)') "IGVB    ", &
                 (Input%Flags%IGVB)
     write(LOUT, '(1x,a,6x,i3)') "IFun    ", &
                 (Input%Flags%IFun)
     write(LOUT, '(1x,a,6x,i3)') "IFunSR  ", &
                 (Input%Flags%IFunSR)
     write(LOUT, '(1x,a,5x,i3)') "IFunSRKer", &
                 (Input%Flags%IFunSRKer)
     write(LOUT, '(1x,a,6x,i3)') "IModG   ", &
                 (Input%Flags%IModG)
     write(LOUT, '(1x,a,6x,i3)') "NGOcc   ", &
                 (Input%Flags%NGOcc)
     write(LOUT, '(1x,a,6x,i3)') "ILoc    ", &
                 (Input%Flags%ILoc)
     write(LOUT, '(1x,a,6x,i3)') "IFreeze ", &
                 (Input%Flags%IFreeze)
     write(LOUT, '(1x,a,6x,i3)') "IAPSG   ", &
                 (Input%Flags%IAPSG)
     write(LOUT, '(1x,a,6x,i3)') "ISERPA  ", &
                 (Input%Flags%ISERPA)
     write(LOUT, '(1x,a,6x,i3)') "IA      ", &
                 (Input%Flags%IA)
     write(LOUT, '(1x,a,6x,i3)') "ICASSCF ", &
                 (Input%Flags%ICASSCF)
     write(LOUT, '(1x,a,6x,i3)') "IDMRG   ", &
                 (Input%Flags%IDMRG)
     write(LOUT, '(1x,a,6x,i3)') "IFlAC   ", &
                 (Input%Flags%IFlAC)
     write(LOUT, '(1x,a,6x,i3)') "IFLSnd  ", &
                 (Input%Flags%IFlSnd)
     write(LOUT, '(1x,a,6x,i3)') "IFlCore ", &
                 (Input%Flags%IFlCore)
     write(LOUT, '(1x,a,6x,i3)') "IFlFrag1 ", &
                 (Input%Flags%IFlFrag1)
     write(LOUT, '(1x,a,6x,i3)') "IFl12   ", &
                 (Input%Flags%IFl12)
     write(LOUT, '(1x,a,6x,i3)') "ISAPT   ", &
                 (Input%Flags%ISAPT)
 endif

write(LOUT,'()')

end subroutine print_Input



subroutine read_memsrt(val,MemVal,MemType)

     character(*), intent(in)  :: val
     integer, intent(out)      :: MemVal
     integer, intent(out)      :: MemType

     character(:), allocatable :: s1,s2

     call split(val,s1,s2)

     read(s1,*) MemVal

     if(trim(uppercase(s2))=='MB') then
        !MemVal = MemVal * 1024_8**2
        MemType = 2
     else if(trim(uppercase(s2))=='GB') then
        !MemVal = MemVal * 1024_8**3
        MemType = 3
     else
        write(lout,'(1x,a)') 'Error in declaration of MemSort!'
        stop
     endif

end subroutine read_memsrt

subroutine read_statearray(val,inst,instates,delim)

     character(*), intent(in) :: val
     character(1), intent(in) :: delim
     integer,intent(inout) :: instates

     integer :: ii,k
     logical :: dot
     integer,allocatable :: inst(:,:)
     character(:), allocatable :: w,v,s1,s2

     w = trim(adjustl(val))
     v = trim(adjustl(val))

     if (len(w) == 0) then
           write(LOUT,'(1x,a)') 'ERROR!!! NO STATES GIVEN FOR Ensamble!'
           stop
     else
           ! check for dots
           k = index(v,'.')
           if(k /= 0) then
              dot=.true.
           else
              dot=.false.
           endif

           ! get number of states
           instates = 0
           dimloop: do
                     k = index(v, delim)
                     instates = instates + 1
                     v = trim(adjustl(v(k+1:)))
                     if (k == 0) exit dimloop
                    enddo dimloop

           ! assign states
           allocate(inst(2,instates))
           instates = 0
           arrloop: do
                     k = index(w, delim)
                     instates = instates + 1
                     if(k /= 0) then
                         if(dot) then
                            call split(w(1:k-1),s1,s2,'.')
                            read(s1, *) inst(1,instates)
                            read(s2, *) inst(2,instates)
                         else
                            s1 = w(1:k-1)
                            read(s1, *) inst(1,instates)
                            inst(2,instates) = 1
                         endif
                         w = trim(adjustl(w(k+1:)))
                         !print*, '1 2',inst(1,instates),inst(2,instates)
                     elseif (k == 0) then
                         !print*, 'last ', w
                         if(dot) then
                            call split(w,s1,s2,'.')
                            read(s1, *) inst(1,instates)
                            read(s2, *) inst(2,instates)
                         else
                            s1 = w
                            read(s1, *) inst(1,instates)
                            inst(2,instates) = 1
                         endif
                         !print*, '1 2',inst(1,instates),inst(2,instates)
                         exit arrloop
                     endif
                  enddo arrloop

     end if

end subroutine read_statearray

subroutine read_trstatearray(val,intrst,delim)

     character(*), intent(in) :: val
     character(1), intent(in) :: delim

     integer :: ii,k
     logical :: dot
     integer,allocatable :: intrst(:,:)
     integer :: instates
     character(:), allocatable :: w,v,s1,s2

     w = trim(adjustl(val))
     v = trim(adjustl(val))

     if (len(w) == 0) then
           write(LOUT,'(1x,a)') 'ERROR!!! NO STATES GIVEN FOR Ensamble!'
           stop
     else
           ! check for dots
           k = index(v,'.')
           if(k /= 0) then
              dot=.true.
           else
              dot=.false.
           endif

           ! get number of states
           instates = 0
           dimloop: do
                     k = index(v, delim)
                     instates = instates + 1
                     v = trim(adjustl(v(k+1:)))
                     if (k == 0) exit dimloop
                    enddo dimloop

           if(instates.gt.1) then
              write(lout,*) 'ONLY SINGLE TRDM POSSIBLE!'
              stop
           endif

           ! assign states
           allocate(intrst(2,instates))
           instates = 0
           arrloop: do
                     k = index(w, delim)
                     instates = instates + 1
                     if(k == 0) then
                         !print*, 'last ', w
                         if(dot) then
                            call split(w,s1,s2,'.')
                            read(s1, *) intrst(1,instates)
                            read(s2, *) intrst(2,instates)
                         else
                            s1 = w
                            read(s1, *) intrst(1,instates)
                            intrst(2,instates) = 1
                         endif
                         !print*, '1 2',inst(1,instates),inst(2,instates)
                         exit arrloop
                     endif
                  enddo arrloop

     end if

end subroutine read_trstatearray

subroutine read_freqarray(val,freqs,infreqs,delim)

     character(*), intent(in) :: val
     character(1), intent(in) :: delim
     integer,intent(inout) :: infreqs

     integer :: ii,k
     logical :: dot
     real*8,allocatable :: freqs(:)
     character(:), allocatable :: w,v,f

     w = trim(adjustl(val))
     v = trim(adjustl(val))

     if (len(w) == 0) then
           write(LOUT,'(1x,a)') 'ERROR!!! NO FREQUENCIES GIVEN!'
           stop
     else
           !! check for dots
           !k = index(v,'.')
           !if(k /= 0) then
           !   dot=.true.
           !else
           !   dot=.false.
           !endif

           ! get number of frequencies
           infreqs = 0
           dimloop: do
                     k = index(v, delim)
                     infreqs = infreqs + 1
                     v = trim(adjustl(v(k+1:)))
                     if (k == 0) exit dimloop
                    enddo dimloop

           ! assign frequencies
           allocate(freqs(infreqs))
           infreqs = 0
           arrloop: do
                     k = index(w, delim)
                     infreqs = infreqs + 1
                     if(k /= 0) then
                         f = w(1:k-1)
                         read(f, *) freqs(infreqs)
                         w = trim(adjustl(w(k+1:)))
                         !print*, '',inst(1,instates),inst(2,instates)
                     elseif (k == 0) then
                         !print*, 'last ', w
                         f = w
                         read(f, *) freqs(infreqs)
                         !print*, '1 2',inst(1,instates),inst(2,instates)
                         exit arrloop
                     endif
                  enddo arrloop

     end if

end subroutine read_freqarray

subroutine split(s, s1, s2, delimiter)
      !
      ! Split a list of words into two pieces:
      ! "keyword    value1 value2" -> "keyword" + "value1 value2".
      !
      character(*), intent(in)               :: s
      character(:), allocatable, intent(out) :: s1
      character(:), allocatable, intent(out) :: s2
      character(1), intent(in), optional :: delimiter

      integer :: k
      character(:), allocatable :: w
      character(1) :: delim

      if (present(delimiter)) then
            delim = delimiter
      else
            delim = " "
      end if

      w = trim(adjustl(s))
      if (len(w) == 0) then
            s1 = ""
            s2 = ""
      else
            k = index(w, delim)
            if (k == 0) then
                  s1 = w
                  s2 = ""
            else
                  s1 = w(1:k-1)
                  s2 = trim(adjustl(w(k+1:)))
            end if
      end if
end subroutine split

subroutine io_text_readline(line, u, eof)
      !
      ! Read a line from a text file. The limit for the line
      ! size is MAXCHUNKS * DEFLEN characters (see the code).
      !
      character(:), allocatable, intent(out) :: line
      integer, intent(in)                    :: u
      logical, optional, intent(out)         :: eof

      character(len=80) :: chunk
      character(len=256) :: errmsg
      integer :: s, ios
      integer :: n
      integer, parameter :: maxchunks = 2**10

      line = ""
      if (present(eof)) eof = .false.

      lineloop: do n = 1, maxchunks
            read(u, "(A)", advance="NO", size=s, &
                  iostat=ios, iomsg=errmsg) chunk

            if (s > 0) then
                  line = line // chunk(1:s)
            end if

            if (ios == iostat_end) then
                  if (present(eof)) eof = .true.
                  exit lineloop
            else if (ios == iostat_eor) then
                  exit lineloop
            else if (ios .ne. 0) then
                  write(*, *) "COULD NOT READ LINE"
                  write(*, *) trim(errmsg)
                  stop
            end if
      end do lineloop
end subroutine io_text_readline

function uppercase(s)
      !
      ! Convert characters to uppercase.
      ! Numbers and special characters are ignored.
      !
      character(:), allocatable :: uppercase
      character(*), intent(in)  :: s
      integer :: idx, k
      character(len=*), parameter :: STR_LETTER_UPPER = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
      character(len=*), parameter :: STR_LETTER_LOWER = "abcdefghijklmnopqrstuvwxyz"

      uppercase = s
      do k = 1, len_trim(s)
            idx = index(STR_LETTER_LOWER, s(k:k))
            if (idx > 0) then
                  uppercase(k:k) = STR_LETTER_UPPER(idx:idx)
            end if
      end do
end function uppercase

function isblank(l)
      logical                      :: isblank
      character(len=*), intent(in) :: l

      if (len_trim(l) .eq. 0) then
            isblank = .true.
      else
            isblank = .false.
      end if
end function isblank

function iscomment(s)
      logical                  :: iscomment
      character(*), intent(in) :: s

      character(:), allocatable :: sl

      iscomment = .false.
      if (.not. isblank(s)) then
            sl = adjustl(s)
            if (sl(1:1) == "!") then
                  iscomment = .true.
            end if
      end if
end function iscomment



end module inputfill
