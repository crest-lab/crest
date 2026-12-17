module test_tblite
  use testdrive,only:new_unittest,unittest_type,error_type,check,test_failed
  use crest_parameters
  use crest_calculator
  use strucrd
  use crest_testmol, only: get_testmol
  use test_helpers, only: test_e, test_g
  implicit none
  private

  public :: collect_tblite

  real(wp),parameter :: thr = 5e+6_wp*epsilon(1.0_wp)
  real(wp),parameter :: thr2 = 10*sqrt(epsilon(1.0_wp))

!========================================================================================!
!========================================================================================!
contains  !> Unit tests for using tblite in crest
!========================================================================================!
!========================================================================================!

!> Collect all exported unit tests
  subroutine collect_tblite(testsuite)
    !> Collection of tests
    type(unittest_type),allocatable,intent(out) :: testsuite(:)

!&<
    testsuite = [ &
#ifdef WITH_TBLITE
    new_unittest("Compiled tblite subproject    ",test_compiled_tblite), &
    new_unittest("GFN2-xTB singlepoint          ",test_gfn2_sp), &
    new_unittest("GFN2-xTB singlepoint (cation) ",test_gfn2_sp_cation), &
    new_unittest("GFN2-xTB singlepoint (anion)  ",test_gfn2_sp_anion), &
    new_unittest("GFN2-xTB singlepoint (S1)     ",test_gfn2_sp_uhf), &
    new_unittest("GFN2-xTB singlepoint (ALPB)   ",test_gfn2_sp_alpb), &
    new_unittest("GFN1-xTB singlepoint          ",test_gfn1_sp), &
    new_unittest("GFN2-xTB spin-polarized       ",test_gfn2_sp_spinpol) &
#else
    new_unittest("Compiled tblite subproject",test_compiled_tblite,should_fail=.true.) &
#endif
    ]
!&>
  end subroutine collect_tblite

  subroutine test_compiled_tblite(error)
    type(error_type),allocatable,intent(out) :: error
#ifndef WITH_TBLITE
    write(*,'("       ...")') 'tblite not compiled, expecting fail.'
    allocate (error)
#endif
  end subroutine test_compiled_tblite

  subroutine test_gfn2_sp(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -42.147463158380759_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &   -0.004487752242140_wp, -0.000711346240072_wp,  0.000004422164841_wp, &
    &    0.005634362546189_wp, -0.026328061332228_wp, -0.000054754510167_wp, &
    &    0.004946048801527_wp,  0.019170217873591_wp,  0.000052031097841_wp, &
    &    0.004141916834604_wp,  0.003789795457963_wp, -0.000032613472094_wp, &
    &   -0.034492420000772_wp, -0.008306534022261_wp, -0.000038549844651_wp, &
    &    0.006099034314247_wp, -0.004026436591110_wp,  0.000034614598904_wp, &
    &    0.017464391491536_wp,  0.007913720841403_wp,  0.000037512385299_wp, &
    &   -0.014424186416761_wp,  0.007079404110621_wp, -0.000112173010722_wp, &
    &   -0.000507487343595_wp, -0.011316409953097_wp,  0.000072913115165_wp, &
    &   -0.015572958723902_wp,  0.012695690090090_wp, -0.000028265341194_wp, &
    &    0.028409899406550_wp, -0.023838232143263_wp, -0.000039688080918_wp, &
    &    0.002527690133545_wp,  0.013657975721102_wp, -0.000010799050903_wp, &
    &   -0.001619011135134_wp, -0.002968794206681_wp,  0.000002893676649_wp, &
    &   -0.006515329457992_wp,  0.007906403753381_wp, -0.000058364122249_wp, &
    &   -0.001453539200851_wp,  0.002783638728611_wp,  0.000004398794037_wp, &
    &    0.002596908343625_wp,  0.000907279408505_wp,  0.003981683485842_wp, &
    &    0.002598744285592_wp,  0.000908311001962_wp, -0.003984457648426_wp, &
    &   -0.003774165613087_wp,  0.008367958950496_wp,  0.000028978030648_wp, &
    &    0.007868100320925_wp,  0.002139539119133_wp,  0.000000731417166_wp, &
    &    0.000932101707044_wp, -0.000165802818748_wp,  0.003249098830930_wp, &
    &    0.000957167451635_wp, -0.000141981017010_wp, -0.003253611423897_wp, &
    &   -0.002069570321846_wp, -0.009289127414772_wp,  0.000103587670973_wp, &
    &    0.000358684569710_wp, -0.000098291491328_wp,  0.002383904434443_wp, &
    &    0.000381370249352_wp, -0.000128917826287_wp, -0.002343493197516_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfn2')
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-7_wp)
    if (allocated(error)) return

    if (any(abs(grad-g_ref) > thr2)) then
      call test_failed(error,"Gradient of energy does not match")
      print'(3es21.14)',grad
      print'("---")'
      print'(3es21.14)',g_ref
      print'("---")'
      print'(3es21.14)',grad-g_ref
    end if

    deallocate (grad)
  end subroutine test_gfn2_sp

!=======================================================================================!

  subroutine test_gfn2_sp_cation(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -41.662902644562010_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &  -0.008679872032774_wp, -0.003805400961311_wp,  0.000003834180911_wp, &
    &   0.008556047998642_wp,  0.007295830004633_wp, -0.000060717060939_wp, &
    &  -0.017208483887802_wp,  0.008001242115354_wp,  0.000045675741145_wp, &
    &   0.014179726751894_wp, -0.003569437307581_wp, -0.000026595113682_wp, &
    &  -0.065966459870871_wp, -0.001432837301635_wp, -0.000024665340384_wp, &
    &   0.035366851181979_wp, -0.022586308605198_wp,  0.000057298228960_wp, &
    &   0.027218396016195_wp,  0.025975019621885_wp,  0.000020408114899_wp, &
    &  -0.024543908506886_wp, -0.000639039031670_wp, -0.000111732822427_wp, &
    &  -0.002428717186058_wp, -0.010439729604431_wp,  0.000058549476953_wp, &
    &  -0.016364067774121_wp,  0.044170649654724_wp, -0.000063259085002_wp, &
    &   0.037221243774337_wp, -0.035586425494768_wp, -0.000030297577891_wp, &
    &   0.004975848027356_wp, -0.023992563300286_wp,  0.000028349502786_wp, &
    &   0.005578332110209_wp,  0.005080543812259_wp,  0.000017002388076_wp, &
    &  -0.004899881299880_wp,  0.007385364554673_wp, -0.000058714171570_wp, &
    &  -0.001139036227949_wp,  0.003005603498946_wp,  0.000006328210033_wp, &
    &   0.003099060784416_wp,  0.001897738353256_wp,  0.003761881410120_wp, &
    &   0.003099379516003_wp,  0.001894343451454_wp, -0.003760478474113_wp, &
    &  -0.004253575758442_wp,  0.006390044239881_wp,  0.000023262094404_wp, &
    &   0.006393015560610_wp,  0.002861591858151_wp, -0.000007273351362_wp, &
    &   0.001014780557331_wp, -0.002192935659021_wp,  0.003407504592390_wp, &
    &   0.001044627158422_wp, -0.002181469349810_wp, -0.003420751857715_wp, &
    &  -0.002157091219082_wp, -0.008075661722938_wp,  0.000093115130480_wp, &
    &  -0.000061005809441_wp,  0.000289517932340_wp,  0.002614718224169_wp, &
    &  -0.000045209864088_wp,  0.000254319241095_wp, -0.002573442440241_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfn2')
    sett%chrg = 1
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-7_wp)
    if (allocated(error)) return

    if (any(abs(grad-g_ref) > thr2)) then
      call test_failed(error,"Gradient of energy does not match")
      print'(3es21.14)',grad
      print'("---")'
      print'(3es21.14)',g_ref
      print'("---")'
      print'(3es21.14)',grad-g_ref
    end if

    deallocate (grad)
  end subroutine test_gfn2_sp_cation

!========================================================================================!

  subroutine test_gfn2_sp_anion(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -42.311955686578870_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &  -0.011470124248468_wp,  0.000454325190199_wp,  0.000004025086488_wp, &
    &   0.035872426389527_wp, -0.008459979038575_wp, -0.000021112034360_wp, &
    &   0.003692915633157_wp, -0.020258371970436_wp,  0.000037721535708_wp, &
    &  -0.019087106988042_wp,  0.017138473116824_wp, -0.000045771315911_wp, &
    &  -0.020213312590080_wp, -0.039924727479355_wp, -0.000028414510933_wp, &
    &   0.009408567378656_wp,  0.033864431731957_wp, -0.000033429902688_wp, &
    &  -0.016485638729007_wp, -0.051197470467238_wp,  0.000036589761996_wp, &
    &   0.045058228408479_wp,  0.033979091700010_wp, -0.000005048980397_wp, &
    &  -0.036758522398462_wp,  0.001990244359853_wp,  0.000018141961965_wp, &
    &   0.021925787866074_wp,  0.005846831358515_wp, -0.000041044957903_wp, &
    &   0.003436087530636_wp, -0.004233454268884_wp, -0.000060952316353_wp, &
    &  -0.023154279145907_wp,  0.024946359693523_wp,  0.000030359123915_wp, &
    &   0.004916212174089_wp,  0.001138594559956_wp, -0.000009402685700_wp, &
    &  -0.008313809273633_wp,  0.002428161008728_wp, -0.000040049386520_wp, &
    &  -0.001208555262708_wp,  0.000961403279648_wp,  0.000003367877498_wp, &
    &   0.004124756467301_wp,  0.001669695499422_wp,  0.003007823548004_wp, &
    &   0.004131886143981_wp,  0.001670329078972_wp, -0.003008983376100_wp, &
    &  -0.002632050557918_wp,  0.006629741968161_wp,  0.000032670651457_wp, &
    &   0.007424244219370_wp,  0.002858486616683_wp, -0.000000133956344_wp, &
    &   0.000371772173643_wp, -0.001850780251332_wp,  0.002001652641065_wp, &
    &   0.000408673367141_wp, -0.001820690218240_wp, -0.002012507891651_wp, &
    &  -0.001161561205350_wp, -0.010738155569101_wp,  0.000113042787059_wp, &
    &  -0.000156327556593_wp,  0.001465254144709_wp,  0.001088505551094_wp, &
    &  -0.000130269795887_wp,  0.001442205956000_wp, -0.001067049211389_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfn2')
    sett%chrg = -1
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-7_wp)
    if (allocated(error)) return

    if (any(abs(grad-g_ref) > thr2)) then
      call test_failed(error,"Gradient of energy does not match")
      print'(3es21.14)',grad
      print'("---")'
      print'(3es21.14)',g_ref
      print'("---")'
      print'(3es21.14)',grad-g_ref
    end if

    deallocate (grad)
  end subroutine test_gfn2_sp_anion

!========================================================================================!

  subroutine test_gfn2_sp_uhf(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -42.015481983629080_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &  -0.008638729837118_wp, -0.001275941657011_wp,  0.000007957537385_wp, &
    &   0.037514922082301_wp,  0.023717860934997_wp, -0.000011112872053_wp, &
    &  -0.023299026416511_wp, -0.030939539454195_wp,  0.000027309919642_wp, &
    &  -0.003125588290741_wp,  0.011162142565367_wp, -0.000039685186165_wp, &
    &  -0.071888331737457_wp, -0.035689824155587_wp, -0.000021366922865_wp, &
    &   0.053928591463225_wp,  0.027610432723052_wp, -0.000019243996875_wp, &
    &  -0.015751645496276_wp, -0.038834973066401_wp,  0.000004640910980_wp, &
    &   0.035631157368594_wp,  0.024130083029640_wp,  0.000001446616832_wp, &
    &  -0.037275298023317_wp, -0.000597754378194_wp,  0.000022868688911_wp, &
    &   0.011890246788258_wp,  0.038223465587391_wp, -0.000064508271280_wp, &
    &   0.022681426557804_wp, -0.023783195803443_wp, -0.000048194481071_wp, &
    &  -0.006331099931959_wp, -0.007696600072005_wp,  0.000050969531469_wp, &
    &   0.002504991121888_wp,  0.000802468239027_wp, -0.000002670254051_wp, &
    &  -0.007099838334093_wp,  0.007181675534387_wp, -0.000064261380715_wp, &
    &  -0.002073638575815_wp,  0.002718119397851_wp,  0.000005207358882_wp, &
    &   0.003175960086725_wp,  0.001471048156951_wp,  0.003688633725860_wp, &
    &   0.003180651974327_wp,  0.001468231663774_wp, -0.003691458958909_wp, &
    &  -0.004351695030722_wp,  0.008596674532843_wp,  0.000025896910289_wp, &
    &   0.007700636041925_wp,  0.002614123552016_wp, -0.000002552322012_wp, &
    &   0.001390838897251_wp, -0.000983282227961_wp,  0.003331806658050_wp, &
    &   0.001420984041601_wp, -0.000962157395917_wp, -0.003341207530395_wp, &
    &  -0.002161111280869_wp, -0.009722432597748_wp,  0.000104941954337_wp, &
    &   0.000477351313694_wp,  0.000411478210057_wp,  0.002100966504236_wp, &
    &   0.000498245217287_wp,  0.000377896681111_wp, -0.002066384140482_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfn2')
    sett%uhf = 2
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-7_wp)
    if (allocated(error)) return

    if (any(abs(grad-g_ref) > thr2)) then
      call test_failed(error,"Gradient of energy does not match")
      print'(3es21.14)',grad
      print'("---")'
      print'(3es21.14)',g_ref
      print'("---")'
      print'(3es21.14)',grad-g_ref
    end if

    deallocate (grad)
  end subroutine test_gfn2_sp_uhf

!========================================================================================!

  subroutine test_gfn2_sp_alpb(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
    real(wp),parameter :: e_ref = -23.983234299793384_wp

    !> setup
    call sett%create('gfn2')
    sett%solvmodel = 'alpb'
    sett%solvent = 'water'
    call calc%add(sett)
    call get_testmol('cytosine',mol)

    !> energy
    call test_e(mol,calc,error,e_ref)
    if (allocated(error)) return

    !> gradient
    call test_g(mol,calc,error)
    if (allocated(error)) return
 
  end subroutine test_gfn2_sp_alpb

!========================================================================================!

  subroutine test_gfn1_sp(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -44.509702451339784_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &    0.003874633213987_wp,  0.001058841664050_wp,  0.000004010132495_wp, &  
    &   -0.006820697815903_wp, -0.025467667208147_wp, -0.000047472704275_wp, &
    &    0.010650204538643_wp,  0.008835966788566_wp,  0.000047997051770_wp, &
    &    0.000318472512888_wp,  0.007424576243087_wp, -0.000028497241728_wp, &
    &   -0.026207800400472_wp, -0.009013375235391_wp, -0.000038669187497_wp, &
    &   -0.001750473728420_wp,  0.003668870753592_wp,  0.000034119493952_wp, &
    &    0.019485861483131_wp,  0.004742782186204_wp,  0.000040473978448_wp, &
    &   -0.011724493022376_wp,  0.007481847734935_wp, -0.000116124549323_wp, &
    &   -0.001224423088802_wp, -0.019133403500940_wp,  0.000124617291725_wp, &
    &   -0.016766618899760_wp,  0.012104298176132_wp, -0.000034576323330_wp, &
    &    0.024844625147691_wp, -0.019287644128199_wp, -0.000049197092067_wp, &
    &    0.011083811277529_wp,  0.017004904025028_wp, -0.000003221055588_wp, &
    &   -0.006459232625454_wp, -0.004286162846774_wp, -0.000004086343732_wp, &
    &   -0.006590040129048_wp,  0.013220910391538_wp, -0.000090165069414_wp, &
    &   -0.001326880708616_wp,  0.002124670840594_wp,  0.000004093024610_wp, &
    &    0.001722713105321_wp,  0.001171656543542_wp,  0.002684536818471_wp, &
    &    0.001725380313342_wp,  0.001170987522855_wp, -0.002688028482816_wp, &
    &   -0.001550167832156_wp,  0.003931581737480_wp,  0.000025224933007_wp, &
    &    0.006357182837352_wp,  0.002289813675783_wp,  0.000003480620835_wp, &
    &    0.000517412225517_wp, -0.000506087340212_wp,  0.001942472921733_wp, &
    &    0.000540625438461_wp, -0.000485737254273_wp, -0.001945673784378_wp, &
    &   -0.001267730219018_wp, -0.007658771744659_wp,  0.000084917355339_wp, &
    &    0.000277986074076_wp, -0.000182942929362_wp,  0.001400429395618_wp, &
    &    0.000289650302091_wp, -0.000209916095429_wp, -0.001350661183856_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfn1')
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    call check(error,io,0)
    if (allocated(error)) return

    call check(error,energy,e_ref,thr=1e-7_wp)
    if (allocated(error)) return

    if (any(abs(grad-g_ref) > thr2)) then
      call test_failed(error,"Gradient of energy does not match")
      print'(3es21.14)',grad
      print'("---")'
      print'(3es21.14)',g_ref
      print'("---")'
      print'(3es21.14)',grad-g_ref
    end if

    deallocate (grad)
  end subroutine test_gfn1_sp

!========================================================================================!

  subroutine test_gfn2_sp_spinpol(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc1,calc2
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: e_nospin,e_spinpol
    real(wp),allocatable :: grad(:,:)
    integer :: io

    call get_testmol('co_cnx6',mol)
    allocate (grad(3,mol%nat))

    !> without spin-polarization
    call sett%create('gfn2')
    sett%chrg = mol%chrg
    sett%uhf  = mol%uhf
    sett%spin_polarized = .false.
    call calc1%add(sett)
    call engrad(mol,calc1,e_nospin,grad,io)
    call check(error,io,0)
    if (allocated(error)) return

    !> with spin-polarization
    call sett%create('gfn2')
    sett%chrg = mol%chrg
    sett%uhf  = mol%uhf
    sett%spin_polarized = .true.
    call calc2%add(sett)
    call engrad(mol,calc2,e_spinpol,grad,io)
    call check(error,io,0)
    if (allocated(error)) return

    !> spin-polarization must lower the energy of this open-shell complex
    if (e_spinpol >= e_nospin) then
      call test_failed(error,"spin-polarized energy is not lower than non-spin-polarized energy")
      write(*,'("  e_nospin  =",f20.10)') e_nospin
      write(*,'("  e_spinpol =",f20.10)') e_spinpol
    end if

    deallocate (grad)
  end subroutine test_gfn2_sp_spinpol

!========================================================================================!
!========================================================================================!
end module test_tblite
