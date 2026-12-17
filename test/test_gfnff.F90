module test_gfnff
  use testdrive,only:new_unittest,unittest_type,error_type,check,test_failed
  use crest_parameters
  use crest_calculator
  use strucrd
  use crest_testmol
  implicit none
  private

  public :: collect_gfnff

  real(wp),parameter :: thr = 5e+6_wp*epsilon(1.0_wp)
  real(wp),parameter :: thr2 = 10*sqrt(epsilon(1.0_wp))

!========================================================================================!
!========================================================================================!
contains  !> Unit tests for using gfnff in crest
!========================================================================================!
!========================================================================================!

!> Collect all exported unit tests
  subroutine collect_gfnff(testsuite)
    !> Collection of tests
    type(unittest_type),allocatable,intent(out) :: testsuite(:)

!&<
    testsuite = [ &
#ifdef WITH_GFNFF
    new_unittest("Compiled gfnff subproject     ",test_compiled_gfnff), &
    new_unittest("GFN-FF singlepoint            ",test_gfnff_sp), &
    new_unittest("GFN-FF singlepoint (cation)   ",test_gfnff_sp_cation), &
    new_unittest("GFN-FF singlepoint (anion)    ",test_gfnff_sp_anion), &
    new_unittest("GFN-FF singlepoint (ALPB)     ",test_gfnff_sp_alpb) &
#else
    new_unittest("Compiled gfnff subproject",test_compiled_gfnff,should_fail=.true.) &
#endif
    ]
!&>
  end subroutine collect_gfnff

  subroutine test_compiled_gfnff(error)
    type(error_type),allocatable,intent(out) :: error
#ifndef WITH_GFNFF
    write(*,'("       ...")') 'gfnff not compiled, expecting fail.'
    allocate (error)
#endif
  end subroutine test_compiled_gfnff

  subroutine test_gfnff_sp(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -4.672769781691195_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &   0.005301519993516_wp,  0.000273969363910_wp,  0.000002235959529_wp, &
    &   0.008167320169453_wp, -0.008221105459789_wp, -0.000025576788636_wp, &
    &  -0.003077691911525_wp, -0.009433778745828_wp,  0.000033248917316_wp, &
    &   0.009917107785739_wp,  0.008085206601650_wp, -0.000022035760389_wp, &
    &  -0.015619889331091_wp, -0.026674405953360_wp,  0.000004837042250_wp, &
    &   0.014524114405198_wp, -0.001977000218303_wp,  0.000067168492967_wp, &
    &   0.006146941767799_wp,  0.009560778231154_wp, -0.000017509764841_wp, &
    &  -0.008819906462314_wp, -0.001068258453272_wp, -0.000077995784271_wp, &
    &  -0.000981945066646_wp,  0.014871861295735_wp,  0.000032975014178_wp, &
    &  -0.006667316982828_wp,  0.007440566142231_wp, -0.000019279207903_wp, &
    &   0.012829096072163_wp, -0.012742592323866_wp, -0.000039626399637_wp, &
    &  -0.023432160358615_wp,  0.020998275104046_wp, -0.000002417368967_wp, &
    &  -0.001888398357184_wp, -0.003908177584031_wp, -0.000013745132793_wp, &
    &  -0.003754858173439_wp,  0.003730236914171_wp, -0.000073759340703_wp, &
    &   0.000742842266713_wp,  0.003621905000371_wp,  0.000003807410713_wp, &
    &   0.001069342816459_wp, -0.000350659204274_wp,  0.003705358718107_wp, &
    &   0.001070966037791_wp, -0.000349869735091_wp, -0.003711548398877_wp, &
    &  -0.002984386787343_wp,  0.000421365885265_wp,  0.000013800916223_wp, &
    &   0.004498452939135_wp,  0.000657641500367_wp,  0.000002341165750_wp, &
    &   0.000369369105619_wp,  0.001498995665630_wp,  0.003778129741047_wp, &
    &   0.000379302397946_wp,  0.001507626030698_wp, -0.003768510774416_wp, &
    &  -0.001010609628770_wp, -0.004606598765027_wp,  0.000057154528590_wp, &
    &   0.001617376038978_wp, -0.001636926923752_wp,  0.003219282060532_wp, &
    &   0.001603411263247_wp, -0.001699054368637_wp, -0.003148335245769_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfnff')
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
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
  end subroutine test_gfnff_sp

!=======================================================================================!

  subroutine test_gfnff_sp_cation(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -3.329306979497689_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &   0.006025074091003_wp, -0.000476042372692_wp,  0.000002594723386_wp, &
    &   0.002976994736022_wp,  0.000679110123221_wp, -0.000027433901244_wp, &
    &  -0.007740931309605_wp, -0.010698988695009_wp,  0.000033493618510_wp, &
    &   0.015674883706273_wp,  0.001863569866581_wp, -0.000014511259609_wp, &
    &  -0.034145312766086_wp, -0.007655401859141_wp,  0.000003678480003_wp, &
    &   0.022998640837640_wp, -0.004730277726491_wp,  0.000060519294456_wp, &
    &   0.006126541241858_wp,  0.009306038831483_wp, -0.000009598559443_wp, &
    &  -0.013550421705873_wp, -0.002922415684323_wp, -0.000095352308788_wp, &
    &  -0.002031345236124_wp,  0.013328112364659_wp,  0.000044228088956_wp, &
    &  -0.007656596068480_wp,  0.014637313211987_wp, -0.000016521692645_wp, &
    &   0.018750366334140_wp, -0.017773053141508_wp, -0.000041509665846_wp, &
    &  -0.007825283100981_wp,  0.003710113869385_wp, -0.000001057489601_wp, &
    &  -0.003459633853259_wp, -0.003295961478440_wp, -0.000018978197538_wp, &
    &  -0.003545993930216_wp,  0.005171738378285_wp, -0.000084843695847_wp, &
    &   0.001188565544665_wp,  0.002934213069201_wp,  0.000003784345455_wp, &
    &   0.001506231875450_wp,  0.000290203213187_wp,  0.002739222076942_wp, &
    &   0.001506589131602_wp,  0.000291284613373_wp, -0.002741773513138_wp, &
    &  -0.003214618308418_wp, -0.001822492620050_wp,  0.000012841222418_wp, &
    &   0.003609376767101_wp,  0.002380793603296_wp,  0.000004305533341_wp, &
    &   0.000281247176497_wp,  0.001032486112906_wp,  0.002667148762691_wp, &
    &   0.000292386114986_wp,  0.001040479865736_wp, -0.002656487300612_wp, &
    &   0.000911179648500_wp, -0.004660449697108_wp,  0.000059733256637_wp, &
    &   0.000667187874330_wp, -0.001290645579071_wp,  0.001915422494796_wp, &
    &   0.000654871198972_wp, -0.001339728269467_wp, -0.001838904313279_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfnff')
    sett%chrg = 1
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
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
  end subroutine test_gfnff_sp_cation

!========================================================================================!

  subroutine test_gfnff_sp_anion(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    !> Energy and gradient references are from gfnff v0.3.2.
    real(wp),parameter :: e_ref = -5.828488221315357_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &   0.003942246007607_wp,  0.000352031019538_wp,  0.000001816824427_wp, &
    &   0.015172860313504_wp, -0.008596892845046_wp, -0.000013027670424_wp, &
    &  -0.003325203487493_wp, -0.012785084718821_wp,  0.000030779598649_wp, &
    &   0.004931546066257_wp,  0.004062140913436_wp, -0.000021466105277_wp, &
    &  -0.023129383518082_wp, -0.028793623387443_wp, -0.000003220456147_wp, &
    &   0.020570400830214_wp,  0.010784240117272_wp,  0.000055858843075_wp, &
    &  -0.003575345894295_wp, -0.001876930621812_wp, -0.000025360409288_wp, &
    &   0.005058452711171_wp,  0.004082841801195_wp, -0.000050979686379_wp, &
    &  -0.002486999808113_wp,  0.015676007210206_wp,  0.000031857438020_wp, &
    &  -0.004592048397985_wp,  0.007416045721721_wp, -0.000027081325655_wp, &
    &   0.006652855193452_wp, -0.007538365309064_wp, -0.000036395910685_wp, &
    &  -0.023190398909547_wp,  0.019126876538256_wp,  0.000006387632273_wp, &
    &  -0.000003062762332_wp, -0.003035327970718_wp, -0.000014028565053_wp, &
    &  -0.003983348027507_wp,  0.001548105946988_wp, -0.000056465028965_wp, &
    &   0.001715331059500_wp,  0.002427129262522_wp,  0.000002864370591_wp, &
    &   0.001896009349505_wp, -0.000518394593001_wp,  0.003050850909373_wp, &
    &   0.001898941195179_wp, -0.000518713053574_wp, -0.003057525505021_wp, &
    &  -0.002715419858019_wp,  0.001076983038031_wp,  0.000014190958799_wp, &
    &   0.003433129231510_wp, -0.000163580403240_wp,  0.000003107279432_wp, &
    &  -0.000495212053491_wp,  0.000908036866556_wp,  0.003288151209133_wp, &
    &  -0.000485808006116_wp,  0.000916416322377_wp, -0.003279012689583_wp, &
    &  -0.001252295577609_wp, -0.003284306841472_wp,  0.000045299911568_wp, &
    &   0.001987161922956_wp, -0.000604543951267_wp,  0.002853149179330_wp, &
    &   0.001975592419733_wp, -0.000661091062641_wp, -0.002799750802192_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfnff')
    sett%chrg = -1
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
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
  end subroutine test_gfnff_sp_anion

!========================================================================================!

  subroutine test_gfnff_sp_alpb(error)
    type(error_type),allocatable,intent(out) :: error
    type(calcdata) :: calc
    type(calculation_settings) :: sett
    type(coord) :: mol
    real(wp) :: energy
    real(wp),allocatable :: grad(:,:)
    integer :: io
!&<
    real(wp),parameter :: e_ref = -4.689881004521161_wp
    real(wp),parameter :: g_ref(3,24) = reshape([&
    &   0.005946208652649_wp,  0.000224811865074_wp,  0.000002359240085_wp, &
    &   0.008277407150046_wp, -0.008053219839783_wp, -0.000024497032410_wp, &
    &  -0.002932707597764_wp, -0.008966714689328_wp,  0.000032565076289_wp, &
    &   0.009324379007395_wp,  0.007161906063066_wp, -0.000020616694963_wp, &
    &  -0.015598834435094_wp, -0.026603386357037_wp,  0.000003395693783_wp, &
    &   0.014222288516666_wp, -0.002328604228673_wp,  0.000066592710130_wp, &
    &   0.006359466557208_wp,  0.009728337263790_wp, -0.000012695623544_wp, &
    &  -0.008059111850361_wp, -0.001016829683581_wp, -0.000067760196060_wp, &
    &  -0.000927818757908_wp,  0.014719058505107_wp,  0.000064283147700_wp, &
    &  -0.007015977194191_wp,  0.007705142260456_wp, -0.000018834371539_wp, &
    &   0.012160923833761_wp, -0.012197711134565_wp, -0.000031516965546_wp, &
    &  -0.023085262509599_wp,  0.020582146940539_wp,  0.000000986513042_wp, &
    &  -0.002531399274647_wp, -0.004380039449959_wp, -0.000014407099030_wp, &
    &  -0.003644260248161_wp,  0.004533871376230_wp, -0.000098969090192_wp, &
    &   0.000763559429034_wp,  0.003493655990505_wp,  0.000003660039402_wp, &
    &   0.001177998829209_wp, -0.000489910550508_wp,  0.003518627656981_wp, &
    &   0.001179477328088_wp, -0.000489381615418_wp, -0.003525552550843_wp, &
    &  -0.002858162870343_wp, -0.000053440747795_wp,  0.000013389639796_wp, &
    &   0.004178983498707_wp,  0.000471382477721_wp,  0.000002347767546_wp, &
    &   0.000260877587770_wp,  0.001522493609407_wp,  0.003713766358189_wp, &
    &   0.000270276289200_wp,  0.001531589701024_wp, -0.003704228231022_wp, &
    &  -0.001005734198409_wp, -0.004218433170956_wp,  0.000052754010299_wp, &
    &   0.001779381146527_wp, -0.001420317681741_wp,  0.003106702346878_wp, &
    &   0.001758041110219_wp, -0.001456406903575_wp, -0.003062352344973_wp  &
    & ], shape(g_ref))
!&>

    !> setup
    call sett%create('gfnff')
    sett%solvmodel = 'alpb'
    sett%solvent = 'water'
    call calc%add(sett)
    call get_testmol('caffeine',mol)
    allocate (grad(3,mol%nat))

    !> calculation
    call engrad(mol,calc,energy,grad,io)
    !write(*,'(F25.15)') energy
    !write(*,'(3(F20.15,"_wp,")," &")') grad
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
  end subroutine test_gfnff_sp_alpb

!========================================================================================!
!========================================================================================!
end module test_gfnff
