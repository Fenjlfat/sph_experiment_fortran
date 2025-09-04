!  SPH_EXPERIMENT_1.f90 
!
!=============================================================================BEG_SPHEP_MEM=========================================================================
module SPHEP_MEM
   !===========================beg_modeling_parametrs======================
   character(150) :: DAT_FILE = "SPH_CYLINDER_L40MM_CU_V135_N5_D4_T300_X.dat"
   character(150) :: DUMP_FILE = "SPH_CYLINDER_L40MM_CU_V135_N5_D4_T300_X.dump"
   !===================SIZE_of_SYSTEM===============================================
   real(8), parameter :: DBP = 0.2d-3            !distance between particles         
   integer, parameter :: LLXX = 100               !number of particles along axis / 2
   integer, parameter :: LLYY = 21               !number of particles along axis / 2
   integer, parameter :: LLZZ = 21               !number of particles along axis / 2
   !================================================================================
   integer, parameter :: VELOCITY0= -135               !initial velocity
   !================================================================================
   integer, parameter :: METALL = 2              ! 1=AL ; 2=CU  
   integer, parameter :: PORE_FORMS = 3          ! 0 - nonpore; 1 - sphere; 2- cube 3-cylinder
   !real(8), dimension(1:3), parameter :: vepsXYZ = [0.333d0,0.333d0,0.333d0]*1.d5             ! velocity of deformation
   real(8), dimension(1:3), parameter :: vepsXYZ = [1.0d0,0.0d0,0.0d0]*1.d5             ! velocity of deformation
   !real(8), dimension(1:3), parameter :: vepsXYZ = [0.5d0,0.5d0,0.0d0]*1.d5             ! velocity of deformation
   real(8), parameter :: RADIUS_SPHERE = 1.d-3  ! sphere pore radius
   real(8), parameter :: RADIUS_CYLINDER = 2.d-3  ! sphere pore radius
   real(8), parameter :: LENGHT_CUBE = 1.4d-3    ! cube pore lenght/2
   real(8), parameter :: INITIAL_TEMP = 300.d0   ! initial temperature
   !integer, parameter :: COMPRESS = 1            ! 1 - uniaxial compress; 2 - biaxial compress; 3 - hydrostatic compress;
   !======================================================================
   integer, parameter :: NUMBER_STEP = 5000000    !general number of steps
   integer, parameter :: WRITE_STEP = 500         !number of steps before write
   integer, parameter :: SHOW_STEP = 100          !number of steps before show on console
   !===========================end_modeling_parametrs======================
   real(8), parameter :: COEF_DTAU = 0.01d0
   
   real(8), parameter :: CC1DD3 = 1.d0 / 3.d0
   real(8), parameter :: CC4DD3 = 4.d0 / 3.d0
   real(8) :: vel_def = 0.d0
   integer :: num_axi = 0
   real(8) :: FORMS_COEFFICIENT = 0.d0
   real(8) :: DEF = 0.d0
   real(8) :: DEF_XX = 0.d0
   real(8) :: DEF_YY = 0.d0
   real(8) :: DEF_ZZ = 0.d0
   real(8) :: FE = 0.d0
   real(8) :: StressXX = 0.d0
   real(8) :: StressYY = 0.d0
   real(8) :: StressZZ = 0.d0
   real(8) :: StressXY = 0.d0
   real(8) :: StressXZ = 0.d0
   real(8) :: StressYZ = 0.d0
   real(8) :: Temperature=0.d0
   real(8) :: VOLUME_CUBE=0.d0
   real(8) :: INITIAL_POROSITY=0.d0
   real(8) :: Solid_Volume=0.d0
   real(8) :: MASS=0.d0
   real(8) :: DENSITY=0.d0
   real(8) :: FS_KK=0.d0
   real(8) :: PRESS = 0.d0
   real(8) :: RHO_DISLOC_1=0.d0
   real(8) :: RHO_DISLOC_2=0.d0
   real(8) :: LENGHT_XX = 0.d0
   real(8) :: DIAM_ZZ=0.d0

   
   
   real(8), parameter :: pi = 3.14159265358979323846264
   real(8), parameter :: DNA = 6.022045000d23  !Ã·ÃšÃ±Ã«Ã® ÃÃ¢Ã®Ã£Ã Ã€Ã°Ã®
   real(8), parameter :: kB = 1.380622d-23  !boltzman
   real(8), parameter :: hP = 6.6260755d-34 !Ã¯Ã®Ã±Ã²Ã®Ã¿Ã­Ã­Ã Ã¿ ÃÃ«Ã Ã­ÃªÃ 
   real(8), parameter :: nuP=0.38d0 !0.38d0 !0.38d0 !Poisson's coefficient  AL==0.34 ; CU==0.31-0.35 
   real(8), parameter :: eps0 = 0.885d-11  !(Ã/Ã¬) ÃœÃ«Ã¥ÃªÃ²Ã°ÃšÃ·Ã¥Ã±ÃªÃ Ã¿ Ã¯Ã®Ã±Ã²Ã®Ã¿Ã­Ã­Ã Ã¿
   real(8), parameter :: C2D3 = 2.d0/3.d0
   !real(8), parameter :: miu = 0.32d0 ! ÃÃ®ÃœÃŽÃŽÃšÃ¶ÃšÃ¥Ã­Ã² ÃÃ³Ã Ã±Ã±Ã®Ã­Ã  (ÃÃ«Ã¿ COPPER)

   !real(8), parameter:: gam = 0.92d0
   
   !
   real(8),dimension(1:3,1:2) :: CMINMAX,CMINMAX0
   
   !======================================================
   !real(8) :: HS, HS_inv, HS2  !scale of the kernel
   integer, parameter :: NDIM = 3  !dimension of the problem
   !======================================================
   integer, parameter :: NPT0 = 270000 !27000 !maximal number of particles
   integer :: NPT  = 125000 !27000 !number of particles
   integer, parameter :: KIN0 =    0 !pointer on the first
   !======================================================
   integer, parameter :: KP0  =  70  !number of variables
   !======================================================
   integer, parameter :: IX   =  1   !x
   integer, parameter :: IY   =  2   !y
   integer, parameter :: IZ   =  3   !z
   integer, parameter :: IVX  =  4   !Vx     `
   integer, parameter :: IVY  =  5   !Vy
   integer, parameter :: IVZ  =  6   !Vz
   integer, parameter :: IMAS =  7   !mass
   integer, parameter :: IDNS =  8   !density
   integer, parameter :: IU   =  9   !internal energy
   integer, parameter :: IP   = 10   !pressure
   integer, parameter :: ISUB = 11   !substance identifier
   integer, parameter :: ICS  = 12   !sound velocity
   integer, dimension(3), parameter :: IXX=[IX,IY,IZ]
   integer, dimension(3), parameter :: IVV=[IVX,IVY,IVZ]
   integer, dimension(3), parameter :: IACS=[13,14,15]
   integer, parameter :: IDDNS = 16   !time derivative of density
   integer, parameter :: IDU   = 17   !time derivative of internal energy
   integer, parameter :: IHS   = 18   !kernel scale
   integer, dimension(3), parameter :: IDX =[19,20,21]
   integer, parameter :: IWSQ  = 22   !
   integer, parameter :: IT    = 23   !
   integer, parameter :: ISNEQ = 24   !
   integer, parameter :: IDZE  = 25   !
   integer, parameter :: IRRF  = 26   !
   integer, parameter :: IDR1  = 27   !
   integer, parameter :: INNF  = 28   !
   integer, parameter :: IVLF  = 29   !
   integer, parameter :: IUXY  = 30   !
   integer, parameter :: IUXZ  = 31   !
   integer, parameter :: IUYZ  = 32   !
   integer, parameter :: IUXX  = 33   !
   integer, parameter :: IUYY  = 34   !
   integer, parameter :: IUZZ  = 35   ! 
   integer, parameter :: IG  = 36     !
   integer, parameter :: ICP  = 37     !
   integer, parameter :: IULL  = 38     !
   integer, parameter :: ISXY = 39 !
   integer, parameter :: ISXZ = 40 !
   integer, parameter :: ISYZ = 41 !
   integer, parameter :: ISXX = 42 !
   integer, parameter :: ISYY = 43 !
   integer, parameter :: ISZZ = 44 !
   integer, parameter :: IB = 45 !
   integer, parameter :: IYY = 46 !
   integer, parameter :: RHOI = 47 !
   integer, parameter :: RHOD = 48 !
   integer, parameter :: QD = 49 !
   integer, parameter :: QI = 50 !
   integer, parameter :: VD = 51 !
   integer, parameter :: KSI = 52 !
   integer, parameter :: TRIPLEKSI = 53 !
   !
   integer, parameter :: IWXX = 54 !
   integer, parameter :: IWYY = 55 !
   integer, parameter :: IWZZ = 56 !
   integer, parameter :: IWXY = 57 !
   integer, parameter :: IWXZ = 58 !
   integer, parameter :: IWYZ = 59 !
   !
   integer, parameter :: IRXY = 60 !
   integer, parameter :: IRXZ = 61 !
   integer, parameter :: IRYZ = 62 !
   !
   integer, parameter :: IKK = 63 !
   integer, parameter :: RHOO = 64!
   integer, parameter :: ICV = 65!
   !
   integer, parameter :: IETA1 = 66!
   integer, parameter :: IMisSTR = 67
   !
   integer, parameter :: IVREALX  =  68   !Vx  physical
   integer, parameter :: IVREALY  =  69   !Vx  physical
   integer, parameter :: IVREALZ  =  70   !Vx  physical
   integer, dimension(3), parameter :: IVREALV=[IVREALX,IVREALY,IVREALZ]
   !======================================================
   real(8) ::  FS(1:NPT0, 1:KP0)  !old
   real(8) :: FSN(1:NPT0, 1:KP0)  !new
   !======================================================DISLOC==============================================================================================================================================!
   integer :: N_DN = 1
   integer :: N_DZET = 1  
   real(8) :: VN
   real(8) :: VB
   real(8), dimension(3) :: VN1
   real(8), dimension(3) :: VB1
   integer:: N_COUNT = 1
   integer:: B_COUNT = 1
   !======================================================
   integer, parameter :: DP0  =  9  !number of variables  
   !======================================================
   integer, parameter :: JRHOD = 1 !
   integer, parameter :: JRHOI = 2 !
   integer, parameter :: JVD = 3 ! 
   integer, parameter :: DNBXX = 4 !
   integer, parameter :: DNBYY = 5 !
   integer, parameter :: DNBZZ = 6 !
   integer, parameter :: DNBXY = 7 !
   integer, parameter :: DNBXZ = 8 !
   integer, parameter :: DNBYZ = 9 !
   !======================================================
   integer, parameter :: NSS0  =  12  !number of groups of dislocations
   !======================================================  
   !======================================================
   real(8) :: DISL(1:NPT0, 1:NSS0, 1: DP0) !
   !===========================================================================================================================================================================================================!
   !real(8), dimension(3), parameter :: DKOEFW=[1.d0/pi , 10.d0/(7.d0*pi) , 2.d0/3.d0]
   real(8), dimension(3), parameter :: DKOEFW=[2.d0/3.d0 , 10.d0/(7.d0*pi) , 1.d0/pi]
   !======================================================
   
   real(8) :: DTAU != 1.d-2 * 1.d-6 / 5000.d0
   real(8) :: TIME
   integer :: NTS
   !======================================================
   integer :: NLIST_EXIT
   integer, parameter :: KNL0=100000		!maximal dimension of neighbours list
   integer, dimension (KNL0) :: NLST		!neighbours list
   !======================================================
   integer, parameter :: NMES0=50		!number of meshs
   integer, parameter :: NNEB0=500		!maximal number of neighbours
   integer, dimension(1:NMES0, 1:NMES0, 1:NMES0, 0:NNEB0) :: NPAT
   integer, dimension(1:NPT0, 1:3) :: MESH
   integer :: NMESX,NMESY,NMESZ
   !======================================================
   real(8) :: XMIN, XMAX, YMIN, YMAX, ZMIN, ZMAX
end module SPHEP_MEM
!=============================================================================END_SPHEP_MEM=========================================================================

    
    
    
    
    
    
    
    
    
    

    
    
    

    
    
    
    
    
!==================================================================================BEG_EOS_KHM================================================================================================================================================================
module EOS_KHM
   
   real(8) :: SUBZ 
   contains
   recursive subroutine EOS_KHT(RO, U, T, P, CS, CV, SBL, KE)
   implicit none
   real(8) :: SBL, CPT
   real(8) :: RO, T, U, P, DMAS, CS, CV
   real(8) :: RO_liq, RO_vap, P_vap
   integer, intent(in) :: KE
   integer :: NSB, NN
   real(8) :: ro0, Lam, Pk, Tk, rok, r, A, K, Btk, m, n, Gam, l, kl, al, C0, C1, C2, a1, b1, a2, b2, miu, ZN, Tmlt
   real(8) :: Ek, fi, pi, tau, eps, del, zz, del_m, del_n, Zc, bet, cex, mn1, Z, alf
   real(8) :: Cz1, Cz12, btZ, Rm32, CS2, ftauS, TH_btZ, LCH_btZ, dZdf, dBdf, cx
   real(8) :: eps_u, eps_t, eps_e, eps_i
   real(8) :: pi_u, pi_t, pi_e
   real(8) :: teps_t, teps_e, teps_i, teps
   real(8) :: feps_u, feps_t, feps_e, feps_i, feps
   real(8) :: tpi_t, tpi_e, tpi
   real(8) :: fpi_u, fpi_t, fpi_e, fpi
   real(8) :: fi_liq, fi_vap, pi_vap
   real(8) :: tau_mlt, xx, U_liq, U_vap, Pliq, CS_liq, CV_liq, Pvap, CS_vap, CV_vap
   real(8), parameter :: C1D3 = 1.d0 / 3.d0, C2D3 = 2.d0 / 3.d0
   real(8) :: RG = 8.314E3 ! J/(kmol*K)
   integer, parameter :: NSUB0=13, NPAR0=26
   !==================================================================================================================================================================================================================================================
   real(8) ES(NSUB0*NPAR0) / &
   !  1       2         3        4       5        6        7        8         9        10      11    12     13        14       15       16       17        18         19         20        21       22       23           24       25      26
   ! SBS     ro0       Lam       Pk      Tk       rok      r        A         K        Btk      m     n     Gam        l       kl       al       C0        C1         C2         a1        b1       a2       b2           miu      ZN      Tmlt

   !"LI"
   3.d0,  0.547d3, 22.950d6,  689.d5, 3223.d0, 0.105d3, 5.210d0, 3.694d0,  8.830d0, 0.575d0, 4.d0, 2.d0, 1.013d0, 2.579d0, &
    0.879d0,  2.628d0, 6.403d0, -3.3760d0,  7.2890d0,  1.4040d0, 2.751d0, 0.904d0, 2.580d-2,    6.939d0,  3.d0,  453.54d0, &

   !"NA"
   11.d0,  1.014d3,  4.728d6,  275.d5, 2573.d0, 0.206d3, 4.922d0, 3.387d0, 10.455d0, 0.650d0, 5.d0, 2.d0, 1.104d0,  4.288d0, &
   1.247d0, 2.683d0, 4.784d0, -0.4325d0, -0.0837d0,  1.2163d0, 2.639d0, 0.447d0, 6.040d-2,   22.990d0, 11.d0,  370.90d0,  &

   !"K "
   19.d0,  0.903d3,  2.311d6,  152.d5, 2223.d0, 0.194d3, 4.655d0, 3.259d0,  9.050d0, 0.832d0, 5.d0, 2.d0, 1.066d0,  4.590d0, &
   1.006d0, 2.153d0, 4.268d0,  0.5510d0, -0.8674d0,  0.1136d0, 3.420d0, 0.383d0, 3.670d-2,   39.098d0, 19.d0,  336.50d0,  &

   !"RB"
   37.d0,  1.613d3,  0.972d6,  159.d5, 2093.d0, 0.346d3, 4.662d0, 3.183d0,  6.646d0, 0.897d0, 5.d0, 2.d0, 1.204d0,  5.454d0, &
   0.747d0, 1.729d0, 4.871d0, -2.8720d0,  3.4480d0,  0.3755d0, 3.195d0, 0.382d0, 3.350d-2,   85.468d0, 37.d0,  312.49d0,  &

   !"CS"
   55.d0,  2.000d3,  0.600d6,  144.d5, 2057.d0, 0.428d3, 4.673d0, 3.108d0,  5.737d0, 1.027d0, 5.d0, 2.d0, 1.028d0,  4.482d0, &
   0.619d0, 1.383d0, 4.509d0, -1.8630d0,  2.5090d0, -0.8070d0, 4.314d0, 0.228d0, 2.040d-2,  132.905d0, 55.d0,  301.50d0,  &

   !"CU"
   29.d0,  9.020d3,  5.296d6, 7460.d5, 8390.d0, 2.390d3, 3.774d0, 3.216d0,  5.276d0, 1.810d0, 6.d0, 4.d0, 1.917d0,  4.871d0, &
   1.479d0, 1.940d0, 4.682d0, -1.6400d0,  3.9360d0, -0.2290d0, 2.934d0, 1.020d0, 3.260d-2,   63.546d0, 29.d0, 1356.00d0,  &

   !"ZN"
   30.d0,  7.320d3,  1.990d6, 2630.d5, 3190.d0, 2.290d3, 3.197d0, 3.269d0,  5.298d0, 0.409d0, 7.d0, 5.d0, 2.370d0,  3.625d0, &
   2.061d0, 6.385d0, 4.726d0, -1.5660d0,  3.6520d0,  0.5750d0, 1.650d0, 2.841d0, 1.090d-2,   65.380d0, 30.d0,  692.50d0,  &

   !"CD"
   48.d0,  8.830d3,  0.995d6, 1600.d5, 2790.d0, 2.740d3, 3.220d0, 3.214d0,  5.301d0, 0.455d0, 8.d0, 6.d0, 2.179d0,  4.055d0, &
   2.905d0, 6.543d0, 4.634d0, -1.5940d0,  2.5880d0, -0.3900d0, 2.641d0, 1.375d0, 1.210d-2,  112.410d0, 48.d0,  593.90d0,  &

   !"HG"
   80.d0, 14.400d3,  0.322d6, 1510.d5, 1763.d0, 4.200d3, 3.429d0, 2.938d0,  3.049d0, 0.318d0, 9.d0, 6.d0, 2.944d0,  7.370d0, &
   2.515d0, 5.185d0, 4.181d0, -0.6970d0,  0.9900d0,  0.8995d0, 1.636d0, 1.025d0, 0.025d-2,  200.590d0, 80.d0,  234.10d0,  &

   !"AL"
   13.d0,  2.710d3,  9.210d6, 4470.d5, 8000.d0, 0.640d3, 4.230d0, 2.490d0,  5.294d0, 1.522d0, 6.d0, 4.d0, 2.121d0, 20.820d0, &
   2.431d0, 2.361d0, 4.384d0, -0.6920d0, -0.6930d0, -0.6920d0, 2.375d0, 0.515d0, 7.300d-2,   26.981d0, 13.d0,  933.24d0,  &

   !"PB"
   82.d0, 11.310d3,  0.945d6, 1840.d5, 4980.d0, 3.250d3, 3.480d0, 3.153d0,  5.294d0, 1.374d0, 7.d0, 5.d0, 2.693d0,  7.253d0, &
   2.048d0, 2.946d0, 4.679d0, -1.1030d0,  5.6810d0,  0.2245d0, 2.163d0, 2.656d0, 0.709d-2,  207.200d0, 82.d0,  600.44d0,  &

   !"BI"
   83.d0, 10.430d3,  1.058d6, 1260.d5, 4200.d0, 2.660d3, 3.920d0, 4.222d0,  5.291d0, 1.437d0, 6.d0, 4.d0, 2.048d0,  2.800d0, &
   1.604d0, 1.750d0, 4.993d0, -1.7430d0,  3.6230d0, -1.0220d0, 3.822d0, 0.479d0, 1.680d-2,  208.980d0, 83.d0,  490.40d0,  &

   !"FE"
   26.d0,  7.820d3,  7.427d6, 8250.d5, 9600.d0, 2.030d3, 3.850d0, 3.465d0,  5.275d0, 1.905d0, 6.d0, 4.d0, 1.805d0,  3.810d0, &
   1.547d0, 1.759d0, 4.832d0, -3.6390d0,  5.0610d0, -0.5360d0, 3.320d0, 0.755d0, 2.480d-2,   55.847d0, 26.d0, 1811.00d0  /
   !==================================================================================================================================================================================================================================================
   !character(8) SUBSTANCES(NSUB0) /"LI", "NA", "K ", "RB", "CU", "ZN", "CD", "HG", "AL", "PB", "BI", "FE"/

   DO NSB = 1 , NSUB0
      IF(int(SBL).eq.int(ES(NPAR0*(NSB-1)+1))) goto 2
   ENDDO
   write(3,1) SBL
   write(6,1) SBL
   1 format(t2,'EOS_1 ERROR!!! : No DATA for SB=',A8)
   stop

   2 continue
   !ïàðàìåòðû óðàâíåíèé
   NN = NPAR0*(NSB-1)
   ro0 = ES(NN+2)
   Lam = ES(NN+3)
   Pk  = ES(NN+4)
   Tk  = ES(NN+5)
   rok = ES(NN+6)
   r   = ES(NN+7)
   A   = ES(NN+8)
   K   = ES(NN+9)
   Btk = ES(NN+10)
   m   = ES(NN+11)
   n   = ES(NN+12)
   Gam = ES(NN+13)
   l   = ES(NN+14)
   kl  = ES(NN+15)
   al  = ES(NN+16)
   C0  = ES(NN+17)
   C1  = ES(NN+18)
   C2  = ES(NN+19)
   a1  = ES(NN+20)
   b1  = ES(NN+21)
   a2  = ES(NN+22)
   b2  = ES(NN+23)
   miu = ES(NN+24)
   ZN  = ES(NN+25)
   Tmlt= ES(NN+26)
   tau_mlt = Tmlt / Tk
   !write(*,*) ro0, Lam, Pk, Tk, rok, r, A, K, Btk, m, n, Gam, l, kl, al, C0, C1, C2, a1, b1, a2, b2, miu, ZN, Tmlt
   !ðàñ÷åò âñïîìîãàòåëüíûõ ïàðàìåòðîâ
   Zc = 0.d0 !!!!
   alf = 0.d0 !!!
   Rm32 = 1.5d0 * RG / miu
   Ek  = Rm32 * Tk  !Äæ/êã
   fi = RO / rok
   tau = T / Tk
   del = fi / r
   zz = l * tau / fi**kl
   del_m = del**(m*C1D3)
   del_n = del**(n*C1D3)
   bet = Btk / fi**C2D3  !!! * -> /
   cx = dexp(al*(fi-1.d0))
   cex=fi*cx
   Z = (Zc + cex) / (1.d0 + cex)
   mn1 = A / (m - n)
   Cz1 = 1.d0 / (1.d0 + zz)
   Cz12 =  Cz1 * Cz1
   btZ = bet*tau/Z
   TH_btZ =  dtanh(btZ)
   dBdf = - C2D3 * bet / fi
   dZdf = (1.d0 - Zc) * (1.d0 + al * fi) * cx / (1.d0 + fi * cx)
   !âíóòðåííÿÿ ýíåðãèÿ
   eps_u = A + mn1 * (n * del_m - m * del_n)
   eps_t = (2.d0 + zz) * Cz1 * tau
   LCH_btZ = btZ
   if(btZ < 1.d2) LCH_btZ = dlog(dcosh(btZ))
   eps_e = Z*Z * LCH_btZ / bet
   eps_i = alf * Zc
   eps = eps_u + eps_t + eps_e + eps_i
   U = eps * Ek
   !äàâëåíèå
   pi_u = r * K * mn1 * C1D3 * m * n * del * (del_m - del_n)
   pi_t = (Gam + zz * C1D3) / (1 + 0.5d0 * zz) * K * fi * eps_t
   pi_e = C2D3 * K * fi *eps_e
   pi = pi_u + pi_t + pi_e
   P = Pk * pi
   !òåïëîåìêîñòü
   teps_t = 1 + Cz12
   teps_e = Z * TH_btZ
   teps_i = 0.d0
   teps = teps_t + teps_e + teps_i
   CV = Rm32 * teps
   !ñêîðîñòü çâóêà
   feps_u = mn1 * n * m * (del_m - del_n) / (3.d0 * r * del)
   feps_t = kl * zz * tau * Cz12 / fi
   feps_e = 2.d0 * eps_e * dZdf / Z - eps_e * dBdf / bet + TH_btZ * tau * ( dBdf *Z / bet - dZdf)
   feps_i = 0.d0
   feps = feps_u + feps_t + feps_e + feps_i
   ftauS = (Pk / (Tk * rok * Rm32) * pi / (fi * fi) - feps) / teps
   tpi_t = C2D3 * K * fi * (zz * zz + 2.d0 * zz + 3.d0 * gam) * Cz12
   tpi_e = C2D3 * K * fi * teps_e
   tpi = tpi_t + tpi_e
   fpi_u = K * mn1 * C1D3 * m * n * del * ((C1D3 * m + 1) * del_m - (C1D3 * n + 1) * del_n)
   fpi_t = K * tau * (kl * zz * (2.d0 * gam - C2D3) * Cz12 +(2.d0 * gam + C2D3 * zz) * Cz1)
   fpi_e = C2D3 * K * (eps_e + fi * feps_e)
   fpi = fpi_u + fpi_t + fpi_e
   CS2 = Pk / rok * (fpi + tpi * ftauS)
   CS = dsqrt(dabs(CS2))
   !ïëîòíîñòè íà ãðàíèöå áèíîäàëè
   !è äàâëåíèå íàñûùåííûõ ïàðîâ
   RO_liq =  0.d0
   RO_vap =  0.d0
   P_vap  = -1.d0
   if(tau <= 1.d0 .and. KE == 1) then
      fi_liq = 1.d0 + a1 * (1.d0 - tau) + b1 * dsqrt(1.d0 - tau)
      fi_vap = dexp(-(fi_liq - 1.d0)**2 * (a2 + b2 * ((fi_liq - 1.d0) / (fi_liq - r))**2))
      pi_vap = dexp((1.d0 - 1.d0 / tau) * (C0 + C1 * tau + C2 * tau * tau))
      !if(SBL == "AL") then
      if(int(SBL) == 13) then
         fi_liq = fi_liq * 1.2d0
         endif
         RO_liq = rok * fi_liq
         RO_vap = rok * fi_vap
         P_vap  = Pk * pi_vap
         if((T > Tmlt) .and. (fi > fi_vap) .and. (fi < fi_liq))then  !îáëàñòü äâóõôàçíîãî ñîñòîÿíèÿ
            xx = (fi_liq / fi - 1.d0) / (fi_liq / fi_vap - 1.d0) !ñóõîñòü ïàðà
            if(P < 0.d0) P = P_vap
            !âíóòðåííÿÿ ýíåðãèÿ æèäêîñòè
            call EOS_KHT(RO_liq, U_liq, T, Pliq, CS_liq, CV_liq, SBL, 0)
            !âíóòðåííÿÿ ýíåðãèÿ ïàðà
            call EOS_KHT(RO_vap, U_vap, T, Pvap, CS_vap, CV_vap, SBL, 0)
            !âíóòðåííÿÿ ýíåðãèÿ ñìåñè
            U = U_liq * (1.d0 - xx) + U_vap * xx
            CS2 = CS_liq**2 * (1.d0 - xx) + CS_vap**2 * xx
            CS = dsqrt(dabs(CS2))
            CV = CV_liq * (1.d0 - xx) + CV_vap * xx
         endif
   endif
   return
end subroutine EOS_KHT
!================================================================


!================================================================
! P(RO,U), T(RO,U)
! óðàâíåíèå ñîñòîÿíèÿ
!
subroutine EOS_KH(RO, U, T, P, CS, CV, SUBS)
   implicit none
   real(8) :: SUBS
   real(8) :: RO, T, U, P, DMAS, CS, CV
   real(8), parameter :: eps_DT = 1.d-6
   integer :: K
   real(8) :: U1, P1, CS1, CV1, DefU, UT, DT, DT1
   if(RO <= 0.d0) return

   if(dabs(U) > 0.d0) then
      DT = T
      DT1 = DT
      do while(DT > eps_DT)
	     !
         call EOS_KHT(RO, UT, T, P, CS, CV, SUBS, 1)
	     !
	     DT1 = DT
	     DT = (U - UT) / CV
	     if(DT*DT1 < 0.d0 .and. dabs(DT) >= dabs(DT1)) DT = 0.5 * DT1
	     if(DT < 0.d0 .and. dabs(DT) >= T) DT = - 0.5 * T
	     T = T + DT
      enddo
   else
      call EOS_KHT(RO, U, T, P, CS, CV, SUBS, 1)
   endif
end subroutine EOS_KH


!======================================
subroutine SLRelax(SBL, RO, T, U, P, CS, CV)
   implicit none
   real(8), intent(in) :: SBL, T
   real(8), intent(out) :: RO, U, P, CS, CV
   !
   real(8) DRO
   integer IPH, KCMP
   U = 0.d0
   call EOS_KHT(RO, U, T, P, CS, CV, SBL, 1)
   do while(dabs(P) > 1.d-3)
      DRO = - P / CS**2
      RO = RO + DRO
      U = 0.d0
      call EOS_KHT(RO, U, T, P, CS, CV, SBL, 1)
   enddo
   !
   return
end subroutine SLRelax
end module EOS_KHM
!==================================================================================END_EOS_KHM================================================================================================================================================================

    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
!=======================================================================BEG_SPHEP_DISLOC===============================================================================
subroutine SPHEP_DISLOC
    use SPHEP_MEM
    implicit none   
    
    integer:: I,J, ALF, BET, II, JJ
    real(8)::SUM, DTAU1
    real(8) ::  CC12, C_FCC 
    real(8), parameter :: AMOL = 64.685d0  !AL !kg/mol               !!!!CU
    real(8), parameter :: EpsL = 8.d0 * 1.6d-19 !eV/b          !ostaetsya dly alumin takoyje        
    real(8), parameter :: VIMB = 0.0642d0                             !скорость иммобилизации  ! posmotret v statye v jap
    real(8), parameter :: RHOD0 = 1.d11			!1/m2                                  ! posmotret v statye v jap   
    real(8), parameter :: DKA = 3.392d0 !10.d0			!anihilation coefficient       ! posmotret v statye v jap
    real(8) :: CT, FORCE, ff, aff, BTR, m1, d1, DNC, BURG, YKF, YY, DKF, VRDT, DMN, C1D3 = 1.d0/3.d0
    real(8) :: LOC_RHOD, LOC_RHOI, DRHOD, DRHOI, DRHOA, DRHOAI, DDMG
        
    do I=1, NPT
        CT = dsqrt(FS(I, IG) / FS(I, IDNS))
        BTR = (0.0046d0 * FS(I,IT) + 0.281d0) * 1.0d-5        !1.2 *10^5   !CU
        !!!!!!!!!!!!!!!!BTR = (0.0046d0 * FS(I,IT) + 0.281d0) * 1.0d-5        !1.2 *10^5   !AL    ! posmotret v statye s KVS
        !Burgers vector
        CC12 = 24.d0 * dsqrt(3.d0)
        C_FCC = 0.5d0 * dsqrt(2.d0) * (4.d0)**(1.d0/3.d0)
        m1   = AMOL*1.d-3 / DNA
        DNC  = FS(I, IDNS) / m1
        d1   = (DNC)**(1.d0/3.d0)
        BURG = C_FCC / d1
        LOC_RHOD = 0.d0
        LOC_RHOI = 0.d0
        YY = (80.d6 + 5.075d0 * FS(I, IG) * BURG * dsqrt(FS(I, RHOI)))*(1.d0-(FS(I, IT)-300.d0)/1060.d0)   !CU
        !YY = (20.d6 + 5.075d0 !коэффициент упрочнения ! posmotret v statye v jap
         !* FS(I, IG) * BURG * dsqrt(FS(I, RHOI)))*(1.d0-(FS(I, IT)-300.d0)/633.d0)   !AL
        if(YY<1.d6)YY=1.d6
        FS(I, IYY) = YY
        do J=1, NSS0
            FORCE =  BURG * (FS(I, ISXX) * DISL(I,J,DNBXX) + FS(I, ISYY) * DISL(I,J,DNBYY) + FS(I, ISZZ) * DISL(I,J,DNBZZ) + &
		                FS(I, ISXY) * 2.d0 * DISL(I,J,DNBXY) + &
		                FS(I, ISXZ) * 2.d0 * DISL(I,J,DNBXZ) + &
		                FS(I, ISYZ) * 2.d0 * DISL(I,J,DNBYZ))
            YKF = dabs(BURG * YY * 0.5d0)
            if(FORCE > YKF) then
                FORCE = FORCE - YKF
            elseif(FORCE < - YKF) then
                FORCE = FORCE + YKF
            else
                FORCE = 0.d0
            endif

            ff = FORCE / (CT * BTR)
            aff = dabs(ff)
            DMN = (108.d0 * aff + CC12 * dsqrt(1.d0 + 6.75d0 * aff**2))**C1D3     !AL and CU
            if(aff>0.d0) DISL(I,J,JVD) =  CT * ff * (dsqrt(dabs(DMN / (6.d0 * aff) - 2.d0/(aff * DMN))))**3
	        !change of mega_ij components at rotation
		    DISL(I,J,DNBXX) = DISL(I,J,DNBXX) + (-2.d0 * DISL(I,J,DNBXY) * FS(I, IRXY) - 2.d0 * DISL(I,J,DNBXZ) * FS(I, IRXZ)) * DTAU
		    DISL(I,J,DNBYY) = DISL(I,J,DNBYY) + ( 2.d0 * DISL(I,J,DNBXY) * FS(I, IRXY) - 2.d0 * DISL(I,J,DNBYZ) * FS(I, IRYZ)) * DTAU
		    DISL(I,J,DNBZZ) = DISL(I,J,DNBZZ) + ( 2.d0 * DISL(I,J,DNBXZ) * FS(I, IRXZ) + 2.d0 * DISL(I,J,DNBYZ) * FS(I, IRYZ)) * DTAU
		    DISL(I,J,DNBXY) = DISL(I,J,DNBXY) + &
                       ((DISL(I,J,DNBXX) - DISL(I,J,DNBYY)) * FS(I, IRXY) - DISL(I,J,DNBXZ) * &
		    FS(I, IRYZ) - DISL(I,J,DNBYZ) * FS(I, IRXZ)) * DTAU
		       DISL(I,J,DNBXZ) = DISL(I,J,DNBXZ) + &
 		       ((DISL(I,J,DNBXX) - DISL(I,J,DNBZZ)) * FS(I, IRXZ) + DISL(I,J,DNBXY) * &
		    FS(I, IRYZ) - DISL(I,J,DNBYZ) * FS(I, IRXY)) * DTAU
		       DISL(I,J,DNBYZ) = DISL(I,J,DNBYZ) + &
		       ((DISL(I,J,DNBYY) - DISL(I,J,DNBZZ)) * FS(I, IRYZ) + DISL(I,J,DNBXY) * &
		    FS(I, IRXZ) - DISL(I,J,DNBXZ) * FS(I, IRXY)) * DTAU
		    !plastic relaxation
		    VRDT = DISL(I,J,JVD) * DISL(I,J,JRHOD) * BURG * DTAU
		    FS(I, IWXX) = FS(I, IWXX) + DISL(I,J,DNBXX) * VRDT 
		    FS(I, IWYY) = FS(I, IWYY) + DISL(I,J,DNBYY) * VRDT 
		    FS(I, IWZZ) = FS(I, IWZZ) + DISL(I,J,DNBZZ) * VRDT 
		    FS(I, IWXY) = FS(I, IWXY) + DISL(I,J,DNBXY) * VRDT 
		    FS(I, IWXZ) = FS(I, IWXZ) + DISL(I,J,DNBXZ) * VRDT 
		    FS(I, IWYZ) = FS(I, IWYZ) + DISL(I,J,DNBYZ) * VRDT 
		    !kinetic equations
		    DRHOD = DISL(I,J,JRHOD) * dabs(FORCE * DISL(I,J,JVD)) * 0.133d0 * BURG / EpsL           !??? AL and CU
		    DRHOI = 0.d0
		    if(DISL(I,J,JRHOD) > RHOD0) DRHOI = VIMB * (DISL(I,J,JRHOD) - RHOD0) * dsqrt(DISL(I,J,JRHOI))
		    !
		    DRHOA = DKA * BURG * dabs(DISL(I,J,JVD)) * DISL(I,J,JRHOD) * (2.d0 * DISL(I,J,JRHOD) + DISL(I,J,JRHOI))
		    DRHOAI = DKA * BURG * dabs(DISL(I,J,JVD)) * DISL(I,J,JRHOD) * DISL(I,J,JRHOI)
		    !
		    DISL(I,J,JRHOD) = DISL(I,J,JRHOD) + DTAU * (DRHOD - DRHOI - DRHOA)
		    DISL(I,J,JRHOI) = DISL(I,J,JRHOI) + DTAU * (DRHOI - DRHOAI)
		    LOC_RHOD = LOC_RHOD + DISL(I,J,JRHOD)
		    LOC_RHOI = LOC_RHOI + DISL(I,J,JRHOI)      
        enddo
        FS(I, RHOD) = LOC_RHOD
        FS(I, RHOI) = LOC_RHOI
        FS(I, IETA1) = 3.d0*BURG**2*FS(I, RHOD)/(16.d0*BTR)
    enddo
    6 format(1pe16.8,20(e16.8))    
    return
end subroutine SPHEP_DISLOC
!=======================================================================END_SPHEP_DISLOC===============================================================================

    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
!=======================================================================BEG_SPHEP_MOVE===============================================================================
subroutine SPHEP_MOVE
   use SPHEP_MEM
   use EOS_KHM
   implicit none
   real(8), parameter :: C1D3 = 1.d0 / 3.d0
   real(8), parameter :: DKFRIC = 0.19d0
   integer :: I, JJ, J, NI, NJ, ALF, BET
   real(8) :: RR2, RR, QQ, HS
   real(8) :: MNO1, MNO3, SUM, DVDT, DWDQ, SUM1, WQ, MNO2, CV
   integer :: NX, NY, NZ
   integer :: NX1, NY1, NZ1, NUM, NN, NQ
   real(8) :: DTAU1, D2WDQ2, MIU, ART, UNDMG
   real(8) :: VEL_TAU, ACS_TAU, AFRIC
   real(8) :: DX_RESCALE,DX_SHIFT
   real(8) :: XX,ZZ
   real(8) :: MIN_XX
   real(8) :: MAX_XX
   real(8) :: MIN_ZZ
   real(8) :: MAX_ZZ
   
   FE=0.d0
   StressXX=0.d0
   StressYY=0.d0
   StressZZ=0.d0
   StressXY=0.d0
   StressXZ=0.d0
   StressYZ=0.d0
   Temperature=0.d0
   Solid_Volume=0.d0
   MASS=0.d0
   DENSITY=0.d0
   FS_KK=0.d0
   PRESS = 0.d0
   RHO_DISLOC_1=0.d0
   RHO_DISLOC_2=0.d0
   LENGHT_XX = 0.d0
   DIAM_ZZ=0.d0
   ZZ=0.d0
   XX=0.d0
   
   DTAU = dabs(FS(1,IHS)/FS(1,ICS))
   do I = 2 , NPT
      DTAU1 = dabs(FS(I,IHS)/FS(I,ICS))
      if(DTAU1 < DTAU) DTAU = DTAU1
   enddo
   !DTAU = DTAU * 0.01d0
   DTAU = DTAU * COEF_DTAU
   do I = 1 , NPT
      if(.true.)then
         FS(I, IRXY) = 0.d0
         FS(I, IRXZ) = 0.d0
         FS(I, IRYZ) = 0.d0
         do ALF = 1, NDIM
            FS(I, IACS(ALF)) = 0.d0
         enddo
         FS(I, IDDNS) = 0.d0
         FS(I, IDU)   = 0.d0
         FS(I,RHOO) = 0.d0
         !FS(I, IWSQ)  = 0.d0
         !Ã¶ÃšÃªÃ« Ã¯Ã® Ã±Ã®Ã±Ã¥Ã€Ã¿Ã¬
         NX = MESH(I, IX)
         NY = MESH(I, IY)
         NZ = MESH(I, IZ)
         NQ = 0
         do NX1 = max(NX-1, 1) , min(NX+1, NMES0)
            do NY1 = max(NY-1, 1) , min(NY+1, NMES0)
               do NZ1 = max(NZ-1, 1) , min(NZ+1, NMES0)
                  NUM = NPAT(NX1,NY1,NZ1,0)
                  do NN = 1 , NUM
                     J = NPAT(NX1,NY1,NZ1,NN)
                     if(J .ne. I)then
                        RR2 = (FS(I,IX) - FS(J,IX))**2 + (FS(I,IY) - FS(J,IY))**2 + (FS(I,IZ) - FS(J,IZ))**2
                        HS = FS(J,IHS)
                        if(RR2 < 4.d0 * HS * HS)then
                           NQ = NQ + 1
                           RR = dsqrt(RR2)
                           QQ = RR / HS !* HS_Inv
                           call FWQ(QQ, HS, WQ)
                           call FDWDQ(QQ, HS, DWDQ)
                           call FD2WDQ2(QQ, HS, D2WDQ2)
                           FS(I, RHOO) = FS(I,RHOO) + FS(J, IMAS) * WQ
                           !
                           !velocity divergence
                           SUM = 0.d0
                           do ALF = 1, NDIM
                              SUM = SUM + (FS(I, IVV(ALF)) - FS(J, IVV(ALF))) * (FS(I, IXX(ALF)) - FS(J, IXX(ALF)))
                           enddo
                           !artificial viscosity
                           if(SUM < 0.d0) then
                              MIU = 3.d0 * SUM / dsqrt(RR2 + 0.01d0 * HS * HS)*2.d0
                              ART = MIU * ( -(FS(I, ICS) + FS(J, ICS)) + 4.d0 * MIU) / (FS(I, IDNS) + FS(J, IDNS))
                           else
                              ART = 0.d0
                           endif
                           !acceleration
                           do ALF = 1, NDIM
                              do BET = 1, NDIM
                                 MNO1 = 0.d0
                                 if(ALF == 1 .and. BET == 1) MNO1 = FS(J,IMAS) * &
                                    ((FS(I,IP) - FS(I,ISXX) + FS(J,IP) - FS(J,ISXX)) / (FS(I,IDNS) * FS(J,IDNS)) + ART)
                                 if(ALF == 2 .and. BET == 2) MNO1 = FS(J,IMAS) * &
                                    ((FS(I,IP) - FS(I,ISYY) + FS(J,IP) - FS(J,ISYY)) / (FS(I,IDNS) * FS(J,IDNS)) + ART)
                                 if(ALF == 3 .and. BET == 3) MNO1 = FS(J,IMAS) * &
                                    ((FS(I,IP) - FS(I,ISZZ) + FS(J,IP) - FS(J,ISZZ)) / (FS(I,IDNS) * FS(J,IDNS)) + ART)
                                 if(ALF == 1 .and. BET == 2) MNO1 = FS(J,IMAS) * &
                                    ((- FS(I,ISXY) - FS(J,ISXY)) / (FS(I,IDNS) * FS(J,IDNS)))
                                 if(ALF == 2 .and. BET == 1) MNO1 = FS(J,IMAS) * &
                                    ((- FS(I,ISXY) - FS(J,ISXY)) / (FS(I,IDNS) * FS(J,IDNS)))
                                 if(ALF == 1 .and. BET == 3) MNO1 = FS(J,IMAS) * &
                                    ((- FS(I,ISXZ) - FS(J,ISXZ)) / (FS(I,IDNS) * FS(J,IDNS)))
                                 if(ALF == 3 .and. BET == 1) MNO1 = FS(J,IMAS) * &
                                    ((- FS(I,ISXZ) - FS(J,ISXZ)) / (FS(I,IDNS) * FS(J,IDNS)))
                                 if(ALF == 2 .and. BET == 3) MNO1 = FS(J,IMAS) * &
                                    ((- FS(I,ISYZ) - FS(J,ISYZ)) / (FS(I,IDNS) * FS(J,IDNS)))
                                 if(ALF == 3 .and. BET == 2) MNO1 = FS(J,IMAS) * &
                                    ((- FS(I,ISYZ) - FS(J,ISYZ)) / (FS(I,IDNS) * FS(J,IDNS)))
                                 FS(I, IACS(ALF)) = FS(I, IACS(ALF)) - MNO1 * DWDQ * (FS(I, IXX(BET)) - FS(J, IXX(BET)))
                                 FS(I, IDU)   = FS(I, IDU)  + 0.5d0 * MNO1 * DWDQ * &
                                    (FS(I, IVV(ALF)) - FS(J, IVV(ALF))) * (FS(I, IXX(BET)) - FS(J, IXX(BET)))
                              enddo
                           enddo
                           FS(I, IDDNS) = FS(I, IDDNS) + FS(J, IMAS) * SUM * DWDQ
                           !rotation rates
                           FS(I, IRXY) = FS(I, IRXY) + 0.5d0*((FS(I, IVV(1)) - FS(J, IVV(1))) * (FS(I, IXX(2)) - FS(J, IXX(2))) - &
                              (FS(I, IVV(2)) - FS(J, IVV(2))) * (FS(I, IXX(1)) - FS(J, IXX(1)))) * DWDQ * FS(J,IMAS) / (FS(J,IDNS))
                           FS(I, IRXZ) = FS(I, IRXZ) + 0.5d0*((FS(I, IVV(1)) - FS(J, IVV(1))) * (FS(I, IXX(3)) - FS(J, IXX(3))) - &
                              (FS(I, IVV(3)) - FS(J, IVV(3))) * (FS(I, IXX(1)) - FS(J, IXX(1)))) * DWDQ * FS(J,IMAS) / (FS(J,IDNS))
                           FS(I, IRYZ) = FS(I, IRYZ) + 0.5d0*((FS(I, IVV(2)) - FS(J, IVV(2))) * (FS(I, IXX(3)) - FS(J, IXX(3))) - &
                              (FS(I, IVV(3)) - FS(J, IVV(3))) * (FS(I, IXX(2)) - FS(J, IXX(2)))) * DWDQ * FS(J,IMAS) / (FS(J,IDNS))
                           !macroscopic deformation
                           FS(I, IUXY) = FS(I, IUXY) - 0.5d0*((FS(I, IVV(1)) - FS(J, IVV(1))) * &
                              (FS(I, IXX(2)) - FS(J, IXX(2)))+(FS(I, IVV(2)) - FS(J, IVV(2))) * &
                              (FS(I, IXX(1)) - FS(J, IXX(1)))) * DWDQ * DTAU * FS(J,IMAS) / (FS(J,IDNS))
                           FS(I, IUXZ) = FS(I, IUXZ) - 0.5d0*((FS(I, IVV(1)) - FS(J, IVV(1))) * &
                              (FS(I, IXX(3)) - FS(J, IXX(3)))+(FS(I, IVV(3)) - FS(J, IVV(3))) * &
                              (FS(I, IXX(1)) - FS(J, IXX(1)))) * DWDQ * DTAU * FS(J,IMAS) / (FS(J,IDNS))
                           FS(I, IUYZ) = FS(I, IUYZ) - 0.5d0*((FS(I, IVV(2)) - FS(J, IVV(2))) * &
                              (FS(I, IXX(3)) - FS(J, IXX(3)))+(FS(I, IVV(3)) - FS(J, IVV(3))) * &
                              (FS(I, IXX(2)) - FS(J, IXX(2)))) * DWDQ * DTAU * FS(J,IMAS) / (FS(J,IDNS))
                           FS(I, IUXX) = FS(I, IUXX) - 0.5d0*((FS(I, IVV(1)) - FS(J, IVV(1))) * &
                              (FS(I, IXX(1)) - FS(J, IXX(1)))+(FS(I, IVV(1)) - FS(J, IVV(1))) * &
                              (FS(I, IXX(1)) - FS(J, IXX(1)))) * DWDQ * DTAU * FS(J,IMAS) / (FS(J,IDNS))
                           FS(I, IUYY) = FS(I, IUYY) - 0.5d0*((FS(I, IVV(2)) - FS(J, IVV(2))) * &
                              (FS(I, IXX(2)) - FS(J, IXX(2)))+(FS(I, IVV(2)) - FS(J, IVV(2))) * &
                              (FS(I, IXX(2)) - FS(J, IXX(2)))) * DWDQ * DTAU * FS(J,IMAS) / (FS(J,IDNS))
                           FS(I, IUZZ) = FS(I, IUZZ) - 0.5d0*((FS(I, IVV(3)) - FS(J, IVV(3))) * &
                              (FS(I, IXX(3)) - FS(J, IXX(3)))+(FS(I, IVV(3)) - FS(J, IVV(3))) * &
                              (FS(I, IXX(3)) - FS(J, IXX(3)))) * DWDQ * DTAU * FS(J,IMAS) / (FS(J,IDNS))
                        endif
                        !
                     endif
                  enddo
               enddo
            enddo
         enddo
      !
      endif
   enddo !(I)

   !
   !FS=FSN
   !
   do I = 1 , NPT
      !change of Wij components at rotation
      FS(I, IWXX) = FS(I, IWXX) + (-2.d0 * FS(I, IWXY) * FS(I, IRXY) - 2.d0 * FS(I, IWXZ) * FS(I, IRXZ)) * DTAU
      FS(I, IWYY) = FS(I, IWYY) + ( 2.d0 * FS(I, IWXY) * FS(I, IRXY) - 2.d0 * FS(I, IWYZ) * FS(I, IRYZ)) * DTAU
      FS(I, IWZZ) = FS(I, IWZZ) + ( 2.d0 * FS(I, IWXZ) * FS(I, IRXZ) + 2.d0 * FS(I, IWYZ) * FS(I, IRYZ)) * DTAU
      FS(I, IWXY) = FS(I, IWXY) + ((FS(I, IWXX) - FS(I, IWYY)) * FS(I, IRXY) - FS(I, IWXZ) * &
         FS(I, IRYZ) - FS(I, IWYZ) * FS(I, IRXZ)) * DTAU
      FS(I, IWXZ) = FS(I, IWXZ) + ((FS(I, IWXX) - FS(I, IWZZ)) * FS(I, IRXZ) + FS(I, IWXY) * &
         FS(I, IRYZ) - FS(I, IWYZ) * FS(I, IRXY)) * DTAU
      FS(I, IWYZ) = FS(I, IWYZ) + ((FS(I, IWYY) - FS(I, IWZZ)) * FS(I, IRYZ) + FS(I, IWXY) * &
         FS(I, IRXZ) - FS(I, IWXZ) * FS(I, IRXY)) * DTAU
      !change of Uij components at rotation
      FS(I, IUXX) = FS(I, IUXX) + (-2.d0 * FS(I, IUXY) * FS(I, IRXY) - 2.d0 * FS(I, IUXZ) * FS(I, IRXZ)) * DTAU
      FS(I, IUYY) = FS(I, IUYY) + ( 2.d0 * FS(I, IUXY) * FS(I, IRXY) - 2.d0 * FS(I, IUYZ) * FS(I, IRYZ)) * DTAU
      FS(I, IUZZ) = FS(I, IUZZ) + ( 2.d0 * FS(I, IUXZ) * FS(I, IRXZ) + 2.d0 * FS(I, IUYZ) * FS(I, IRYZ)) * DTAU
      FS(I, IUXY) = FS(I, IUXY) + ((FS(I, IUXX) - FS(I, IUYY)) * FS(I, IRXY) - FS(I, IUXZ) * &
         FS(I, IRYZ) - FS(I, IUYZ) * FS(I, IRXZ)) * DTAU
      FS(I, IUXZ) = FS(I, IUXZ) + ((FS(I, IUXX) - FS(I, IUZZ)) * FS(I, IRXZ) + FS(I, IUXY) * &
         FS(I, IRYZ) - FS(I, IUYZ) * FS(I, IRXY)) * DTAU
      FS(I, IUYZ) = FS(I, IUYZ) + ((FS(I, IUYY) - FS(I, IUZZ)) * FS(I, IRYZ) + FS(I, IUXY) * &
         FS(I, IRXZ) - FS(I, IUXZ) * FS(I, IRXY)) * DTAU
      !stress deviators
      FS(I, IULL) = FS(I, IUXX) + FS(I, IUYY) + FS(I, IUZZ)
      FS(I, ISXY) = 2.d0*FS(I, IG)*(FS(I, IUXY) - FS(I, IWXY))
      FS(I, ISXZ) = 2.d0*FS(I, IG)*(FS(I, IUXZ) - FS(I, IWXZ))
      FS(I, ISYZ) = 2.d0*FS(I, IG)*(FS(I, IUYZ) - FS(I, IWYZ))
      FS(I, ISXX) = 2.d0*FS(I, IG)*(FS(I, IUXX) - C1D3*FS(I, IULL) - FS(I, IWXX))
      FS(I, ISYY) = 2.d0*FS(I, IG)*(FS(I, IUYY) - C1D3*FS(I, IULL) - FS(I, IWYY))
      FS(I, ISZZ) = 2.d0*FS(I, IG)*(FS(I, IUZZ) - C1D3*FS(I, IULL) - FS(I, IWZZ))
	  FS(I, IMisSTR) = dsqrt((FS(I, ISXX) - FS(I, ISYY))**2 + (FS(I, ISYY) - FS(I, ISZZ))**2 + (FS(I, ISZZ) - FS(I, ISXX))**2 + &
           6.d0 * (FS(I, ISXY)**2 + FS(I, ISXZ)**2 + FS(I, ISYZ)**2))/ dsqrt(2.d0)
      MNO2 = 1.d0
      FS(I, IDNS) = FS(I, IDNS) + FS(I, IDDNS) * DTAU * MNO2
      FS(I,  IU)   = FS(I, IU)   + FS(I, IDU)   * DTAU * MNO2    !internal energy
      
      !EOS BRASS
      call EOS_KH(FS(I,IDNS),FS(I,IU),FS(I,IT),FS(I,IP),FS(I,ICS),FS(I,ICV),SUBZ)
      !
      FS(I,IKK)=FS(I,IDNS)*FS(I,ICS)**2
      FS(I,IG)=1.5d0*FS(I,IKK)*(1.d0-2.d0*FS(I, ICP))/(1.d0+FS(I, ICP))
      FS(I,ICV)=FS(I,ICV)
      
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      
      FE= FE + FS(I,IMAS)*(FS(I, IU) + 0.5d0*(FS(I, IVX)**2+FS(I, IVY)**2+FS(I, IVZ)**2)) !full energy
   
      StressXX=StressXX+FS(I,ISXX)
      StressYY=StressYY+FS(I,ISYY)
      StressZZ=StressZZ+FS(I,ISZZ)
      StressXY=StressXY+FS(I,ISXY)
      StressXZ=StressXZ+FS(I,ISXZ)
      StressYZ=StressYZ+FS(I,ISYZ)
      DENSITY=DENSITY+FS(I, IDNS)
      Solid_Volume=Solid_Volume+(FS(I, IMAS)/FS(I, IDNS))
      Temperature=Temperature+FS(I,IT)
      FS_KK = FS_KK + FS(I, IG)
      PRESS = PRESS + FS(I, IP)
      RHO_DISLOC_1=RHO_DISLOC_1+FS(J, RHOD)
      RHO_DISLOC_2=RHO_DISLOC_2+FS(J, RHOI)
      
      XX=FS(I, IX)
      ZZ=FS(I, IZ)
      
      if(XX<=MIN_XX) MIN_XX=XX
      if(XX>=MAX_XX) MAX_XX=XX
      if(ZZ<=MIN_ZZ) MIN_ZZ=ZZ
      if(ZZ>=MAX_ZZ) MAX_ZZ=ZZ
      
      LENGHT_XX = dabs(MIN_XX)+dabs(MAX_XX)
      DIAM_ZZ=dabs(MIN_ZZ)+dabs(MAX_ZZ)
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      !
      !do ALF = 1, NDIM
	  !   FS(I, IDX(ALF)) = FS(I, IDX(ALF)) + FS(I, IVREALV(ALF)) * DTAU
	  !   FS(I, IXX(ALF)) = FS(I, IXX(ALF)) + FS(I, IVREALV(ALF)) * DTAU
	  !   FS(I, IVREALV(ALF)) = FS(I, IVREALV(ALF)) + FS(I, IACS(ALF)) * DTAU
         !FS(I, IVV(ALF)) = FS(I, IVV(ALF)) + FS(I, IACS(ALF)) * DTAU
      !enddo
      do ALF = 1, NDIM
	     FS(I, IDX(ALF)) = FS(I, IDX(ALF)) + FS(I, IVV(ALF)) * DTAU
	     FS(I, IXX(ALF)) = FS(I, IXX(ALF)) + FS(I, IVV(ALF)) * DTAU
	     FS(I, IVV(ALF)) = FS(I, IVV(ALF)) + FS(I, IACS(ALF)) * DTAU
      enddo
      if(FS(I, IXX(1)) < -DBP*LLXX) then
	     FS(I, IXX(1)) = -DBP*LLXX !-FS(I, IXX(2)) !0.d0
	     FS(I, IDX(1)) = 0.d0
	     FS(I, IVV(1)) = 0.d0
	  endif
      !Uniaxial
      !if (COMPRESS == 1) then
      !   vel_def = veps/2
      !   num_axi = 1
      !endif
      !Biaxial
      !if (COMPRESS == 2) then
      !   vel_def = veps/4
      !   num_axi = 2
      !endif
      !TRI-Axial
      !if (COMPRESS == 3) then
      !   vel_def = veps/6
      !   num_axi = NDIM
      !endif
      
      !Rescale
      !do ALF = 1, 3 !num_axi  
      !   DX_RESCALE=-FS(I, IXX(ALF))*vepsXYZ(ALF)*DTAU
      !   !
      !   FS(I, IDX(ALF)) = FS(I, IDX(ALF))+DX_RESCALE
      !   FS(I, IVV(ALF)) = FS(I, IVREALV(ALF))+DX_RESCALE/DTAU
      !   FS(I, IXX(ALF)) = FS(I, IXX(ALF))+DX_RESCALE
      !enddo

      !Boundary condition
      !if(.true.) then
      !   do ALF = 1, 3 !num_axi   !TRI-Axial
      !      if(FS(I,IXX(ALF))<CMINMAX(ALF,1)) then
      !         DX_SHIFT = CMINMAX(ALF,1)-FS(I,IXX(ALF))
      !         FS(I, IDX(ALF)) = FS(I, IDX(ALF))+DX_SHIFT
      !         FS(I, IVV(ALF)) = FS(I, IVV(ALF))+DX_SHIFT/DTAU
      !         FS(I, IXX(ALF)) = CMINMAX(ALF,1)
      !      endif
      !      if(FS(I,IXX(ALF))>CMINMAX(ALF,2)) then
      !            DX_SHIFT = CMINMAX(ALF,2)-FS(I,IXX(ALF))
	  !        FS(I, IDX(ALF)) = FS(I, IDX(ALF))+DX_SHIFT
      !            FS(I, IVV(ALF)) = FS(I, IVV(ALF))+DX_SHIFT/DTAU
      !            FS(I, IXX(ALF)) = CMINMAX(ALF,2)
      !      endif
      !   enddo
      !endif
   enddo
   !
   TIME = TIME + DTAU
   return
end subroutine SPHEP_MOVE
!=======================================================================END_SPHEP_MOVE===============================================================================















!======================================================
subroutine FWQ(QQ,HS,WQ)
   use SPHEP_MEM
   implicit none
   real(8), intent(in) :: QQ, HS
   real(8), intent(out) :: WQ
   real(8) :: QM2
   !
   if(QQ <= 1.d0)then
      WQ = 1.d0 - 1.5d0 * QQ * QQ + 0.75d0 * QQ * QQ * QQ
   elseif(QQ <= 2.d0)then
      QM2 = 2.d0 - QQ
      WQ = 0.25d0 * QM2 * QM2 * QM2
   else
      WQ = 0.d0
   endif
   WQ=WQ*DKOEFW(NDIM)/(HS**NDIM)
   !DKOEFW = (DKOEFW0 / HS**NDIM) / HS**2
return
end
!======================================================

!======================================================
subroutine FDWDQ(QQ,HS,DWDQ)
   use SPHEP_MEM
   implicit none
   real(8), intent(in) :: QQ, HS
   real(8), intent(out) :: DWDQ
   real(8) :: QM2
   !
   if(QQ <= 1.d0)then
      DWDQ = - 3.d0 * QQ + 2.25d0 * QQ * QQ
   elseif(QQ <= 2.d0)then
      QM2 = 2.d0 - QQ
      DWDQ = - 0.75d0 * QM2 * QM2
   else
      DWDQ = 0.d0
   endif
   DWDQ=DWDQ*DKOEFW(NDIM)/(QQ*HS**(NDIM+2))
return
end
!======================================================


!======================================================
subroutine FD2WDQ2(QQ,HS,DWDQ)
   use SPHEP_MEM
   implicit none
   real(8), intent(in) :: QQ, HS
   real(8), intent(out) :: DWDQ
   real(8) :: QM2
   !
   if(QQ <= 1.d0)then
      DWDQ = - 3.d0 + 4.5d0 * QQ
   elseif(QQ <= 2.d0)then
      QM2 = 2.d0 - QQ
      DWDQ =  1.5d0 * QM2
   else
      DWDQ = 0.d0
   endif
   DWDQ=DWDQ*DKOEFW(NDIM)/(HS**(NDIM+2))
   return
end
!======================================================













!=======================================================================BEG_SPHEP_NLIST===============================================================================
subroutine SPHEP_NLIST
   use SPHEP_MEM
   implicit none
   integer :: I, J, NI, NJ, ALF, BET
   integer :: NL_POINTER, NL_NUMB
   real(8) :: RR2, HS, HS5, HS_SQ
   real(8) :: DXX1, DYY1, DZZ1
   real(8) :: XX, YY, ZZ
   integer :: NX, NY, NZ, NUM
   real(8) :: HMAX !,HMAX1
   XMAX = FS(1, IX)
   XMIN = XMAX
   YMAX = FS(1, IY)
   YMIN = YMAX
   ZMAX = FS(1, IZ)
   ZMIN = ZMAX 
   !
   HMAX = FS(1, IHS)
   do I = 2 , NPT
      !
      XX = FS(I, IX)    
      YY = FS(I, IY)   
      ZZ = FS(I, IZ)
      !
      if(XMIN > XX) XMIN = XX
      if(XMAX < XX) XMAX = XX
      if(YMIN > YY) YMIN = YY
      if(YMAX < YY) YMAX = YY
      if(ZMIN > ZZ) ZMIN = ZZ
      if(ZMAX < ZZ) ZMAX = ZZ
      !
      if(HMAX < FS(I, IHS)) HMAX = FS(I, IHS)
   enddo

   if(HMAX<=0.d0) then
      write(*,*) "ERROR message from SPHEP_NLIST: ZERO Kernel Scale HMAX"
      NLIST_EXIT = 1
   endif
   NMESX=min(int((XMAX-XMIN)/(2.d0*HMAX)),NMES0)
   NMESY=min(int((YMAX-YMIN)/(2.d0*HMAX)),NMES0)
   NMESZ=min(int((ZMAX-ZMIN)/(2.d0*HMAX)),NMES0)
   if(max(NMESX,NMESY,NMESZ)>NMES0) then
      write(*,*) "ERROR message from SPHEP_NLIST: Increse upto NMES0=",max(NMESX,NMESY,NMESZ)
      NLIST_EXIT = 1
   endif
   DXX1 = 1.d0 / (XMAX - XMIN)
   DYY1 = 1.d0 / (YMAX - YMIN)
   DZZ1 = 1.d0 / (ZMAX - ZMIN)
   
   NPAT = 0
   do I = 1 , NPT
      !
      NX = int((FS(I, IX) - XMIN) * DXX1 * (NMESX - 1)) + 1
      NY = int((FS(I, IY) - YMIN) * DYY1 * (NMESY - 1)) + 1
      NZ = int((FS(I, IZ) - ZMIN) * DZZ1 * (NMESZ - 1)) + 1
      if(NX > NMESX) NX = NMESX
      if(NY > NMESY) NY = NMESY
      if(NZ > NMESZ) NZ = NMESZ
      MESH(I, IX) = NX
      MESH(I, IY) = NY
      MESH(I, IZ) = NZ
      !
      NUM = NPAT(NX,NY,NZ,0) + 1
      if(NUM > NNEB0) then
         write(*,'("ERROR(NLIST): Increase NNEB0: ", I9, " is not enough!!!")') NNEB0
         write(*,*) I,NX,NY,NZ
         write(*,*) FS(I, IX),FS(I, IY),FS(I, IZ)
         NLIST_EXIT = 1
         exit
      endif
      NPAT(NX,NY,NZ,NUM) = I
      NPAT(NX,NY,NZ,0) = NUM
   enddo
   return
end subroutine SPHEP_NLIST
!=======================================================================END_SPHEP_NLIST===============================================================================

    
    
    
    
    
    
    
    
    
    
    
    
    
    
!=======================================================================BEG_SPOUT===============================================================================
subroutine SPOUT
   use SPHEP_MEM
   implicit none
   logical :: LFirst = .True.
  
   integer :: J
   real(8) :: SCALE = 1.d3
   real(8) :: WPLI, UMCI
   character(145) :: Title
   Title="ITEM: ATOMS id type x y z vx vy vz c_dns c_pres c_t Sxx Syy Szz Sxy Sxz Syz"//&
         " uxx uyy uzz uxy uxz uyz wxx wyy wzz wxy wxz wyz RhoD RhoI YY Si Wi Ui"
   !
   if(LFirst) then
      open(unit=10, file = DUMP_FILE)
      LFirst = .False.	
   endif
   !
   write(10,"(t1,A14)") "ITEM: TIMESTEP"
   write(10,*) NTS
   write(10,"(t1,A21)") "ITEM: NUMBER OF ATOMS"
   write(10,*) NPT
   write(10,"(t1,A25)") "ITEM: BOX BOUNDS pp pp pp"
   write(10,9) XMIN*SCALE, XMAX*SCALE
   write(10,9) YMIN*SCALE, YMAX*SCALE
   write(10,9) ZMIN*SCALE, ZMAX*SCALE
   write(10,"(t1,A145)") Title
   do J = 1 , NPT
      !STRI = dsqrt((FS(J, ISXX) - FS(J, ISYY))**2 + (FS(J, ISYY) - FS(J, ISZZ))**2 + (FS(J, ISZZ) - FS(J, ISXX))**2 + &
      !6.d0 * (FS(J, ISXY)**2 + FS(J, ISXZ)**2 + FS(J, ISYZ)**2)) * 1.d-9 / dsqrt(2.d0)
      WPLI = dsqrt((FS(J, IWXX) - FS(J, IWYY))**2 + (FS(J, IWYY) - FS(J, IWZZ))**2 + (FS(J, IWZZ) - FS(J, IWXX))**2 + &
         1.5d0 * (FS(J, IWXY)**2 + FS(J, IWXZ)**2 + FS(J, IWYZ)**2)) * 1.d0 / dsqrt(2.d0)
      UMCI = dsqrt((FS(J, IUXX) - FS(J, IUYY))**2 + (FS(J, IUYY) - FS(J, IUZZ))**2 + (FS(J, IUZZ) - FS(J, IUXX))**2 + &
         1.5d0 * (FS(J, IUXY)**2 + FS(J, IUXZ)**2 + FS(J, IUYZ)**2)) * 1.d0 / dsqrt(2.d0)
      write(10,10) J, 1, (FS(J,IX)*SCALE), (FS(J,IY)*SCALE), (FS(J,IZ)*SCALE), FS(J,IVX), FS(J,IVY), &
      FS(J,IVZ), FS(J,IDNS), FS(J,IP)*1.d-9, FS(J,IT), FS(J, ISXX)*1.d-9, FS(J, ISYY)*1.d-9, &
      FS(J, ISZZ)*1.d-9, FS(J, ISXY)*1.d-9, FS(J, ISXZ)*1.d-9, FS(J, ISYZ)*1.d-9, FS(J,IUXX), &
      FS(J,IUYY), FS(J,IUZZ), FS(J,IUXY), FS(J,IUXZ), FS(J,IUYZ), FS(J,IWXX), FS(J,IWYY), FS(J,IWZZ), &
      FS(J,IWXY), FS(J,IWXZ), FS(J,IWYZ), FS(J, RHOD), FS(J, RHOI), FS(J, IYY)*1.d-9,FS(J,IMisSTR)*1.d-9,WPLI,UMCI
   enddo
   
!   if (COMPRESS == 1) then
!      !одноосное сжатие
      DEF = TIME*(vepsXYZ(1)+vepsXYZ(2)+vepsXYZ(3))
      DEF_XX = TIME*vepsXYZ(1)
      DEF_YY = TIME*vepsXYZ(2)
      DEF_ZZ = TIME*vepsXYZ(3)
!   endif
!   if (COMPRESS == 2) then
!      !двухосное сжатие
!      DEF = TIME*veps
!      DEF_XX = TIME*veps/2
!      DEF_YY = TIME*veps/2
!      DEF_ZZ = 0.d0
!   endif
!   if (COMPRESS == 3) then
!      !всестороннее сжатие
!      DEF = TIME*veps
!      DEF_XX = TIME*veps/3
!      DEF_YY = TIME*veps/3
!      DEF_ZZ = TIME*veps/3
!   endif
   
   write(*,*) NPT
   
   !show on console
   write(*,'(" WRITE at NTS = ",I9"; TIME =", 1pe10.2"; LENGHT_XX =", 1pe10.2"; DIAM_ZZ =", 1pe10.2"; SXX =", 1pe10.2)') NTS, TIME, LENGHT_XX, DIAM_ZZ,(StressXX/NPT-PRESS/NPT)*1.d-9

   
   !write dat_file
   write(105,'( I9, f30.9, f20.7, f20.7, f20.9, f20.4, f20.4)') &
   NTS, TIME, LENGHT_XX, DIAM_ZZ, &
     (StressXX/NPT-PRESS/NPT)*1.d-9, Temperature/NPT, FE
   
   
   9 format(1pe14.5, 40(e14.5))
   10 format(t1, I6, I2, 1pe14.5, 40(e14.5))
   return
end subroutine SPOUT
!=======================================================================END_SPOUT===============================================================================



!====================================!
subroutine ZERO_MEM
   use SPHEP_MEM
   implicit none
   integer :: i,j,k,l,m,n,o,p
   FS=0.d0
   DISL=0.d0
   NPAT=0
   MESH=0
end subroutine ZERO_MEM
!====================================!





!====================================!
!SPH in Elastic-Plastic approximation!
!====================================!
program SPHEP
   use SPHEP_MEM
   use EOS_KHM
   implicit none
   integer :: I, J, NX, NY, NZ, NNX,NNY,NNZ
   real(8) :: h, CV
   real(8) :: XX, YY, ZZ
   integer :: SPH_EXIT
   real(8) :: DNS_EOS,E_EOS,P_EOS,T_EOS,CS_EOS,CV_EOS
   logical :: LCONT
   integer :: ALF,KK
   real(8) :: USLOVIE_VOID

   call ZERO_MEM
   call SRAND(464382)
   !initial density and energy
   LCONT=.true.
   DNS_EOS=8.d3
   if (METALL == 1) SUBZ = 13.d0 !AL
   if (METALL == 2) SUBZ = 29.d0 !CU
   T_EOS = INITIAL_TEMP
   call SLRelax(SUBZ,DNS_EOS,T_EOS,E_EOS,P_EOS,CS_EOS,CV_EOS)
   write(*,"(t2,'EOS KH: Equilibr. dens=',f5.2,'[g/cm3], eng=',f5.2,'[kJ/g];')") DNS_EOS*1.d-3,E_EOS*1.d-6
   write(*,"('at P=',1pe10.2,'[GPa] and T=',0pf9.4,'K')") P_EOS,T_EOS
   write(*,*)

   open(unit=105, file = DAT_FILE)
     
   write(*,'("Dont forget to check the particle ID in SPOUT_1")')
   h = DBP

   NPT = 0
   !VOLUME_CUBE=((LLLL*2)*h)**3
   !do NX = -LLLL, LLLL
   do NX = -LLXX, LLXX
      !do NY = -LLLL, LLLL
      do NY = -LLYY, LLYY
         !do NZ = -LLLL, LLLL
         do NZ = -LLZZ, LLZZ
         
            XX = (dble(NX)) * h
            YY = (dble(NY)) * h
            ZZ = (dble(NZ)) * h
            
            !select pore forms
            !====================================! 
            if (PORE_FORMS == 0) then   !nonpore
               !FORMS_COEFFICIENT = 0.d0
               USLOVIE_VOID = 1.4
            endif
            !=========
            if (PORE_FORMS == 1) then   !sphere
               FORMS_COEFFICIENT = 1.d0    
               !INITIAL_POROSITY=(CC4DD3*pi*RADIUS_SPHERE**3)/VOLUME_CUBE
               if(dsqrt(XX**2+YY**2+ZZ**2) > RADIUS_SPHERE) then
                  USLOVIE_VOID = 1.4
               else
                  USLOVIE_VOID = 0.0
               endif
            endif
            !=========
            if (PORE_FORMS == 2) then   !cube     
               !INITIAL_POROSITY = ((2.d0*LENGHT_CUBE)**3)/VOLUME_CUBE
               FORMS_COEFFICIENT = 1.241d0
               if(XX <= -LENGHT_CUBE .or. YY <= -LENGHT_CUBE .or. ZZ <= -LENGHT_CUBE .or. XX >= LENGHT_CUBE .or. YY >= LENGHT_CUBE .or. ZZ >= LENGHT_CUBE) then
                  USLOVIE_VOID = 1.4
               else
                  USLOVIE_VOID = 0.0
               endif
            endif
            !====================================!
            !=========
            if (PORE_FORMS == 3) then   !cylinder     
               FORMS_COEFFICIENT = 0.d0    
               !INITIAL_POROSITY=(CC4DD3*pi*RADIUS_SPHERE**3)/VOLUME_CUBE
               if(dsqrt(ZZ**2+(XX)**2) > RADIUS_CYLINDER .and. &
                   dsqrt(ZZ**2+(XX+40*h)**2) > RADIUS_CYLINDER .and. &
                   dsqrt(ZZ**2+(XX+80*h)**2) > RADIUS_CYLINDER .and. &
                   dsqrt(ZZ**2+(XX-40*h)**2) > RADIUS_CYLINDER .and. &
                   dsqrt(ZZ**2+(XX-80*h)**2) > RADIUS_CYLINDER) then
                  USLOVIE_VOID = 1.4
               else
                  USLOVIE_VOID = 0.0
               endif
            endif
            !====================================!
            !filling the system with particles
            !=======================================================================!
            if(ZZ**2+YY**2<(LLZZ*h)**2) then
             if(USLOVIE_VOID > 1.0) then
               NPT = NPT + 1
               I = NPT
               if(NPT > NPT0) then
                  write(*,'("ERROR: Increase NPT0: ", I9, " is not enough!!!")') NPT0
                  read(*,*)
                  stop
                endif
               !
               FS(I, IX) = XX
               FS(I, IY) = YY
               FS(I, IZ) = ZZ
               !
               if(XX<=CMINMAX0(1,1)) CMINMAX0(1,1)=XX
               if(XX>=CMINMAX0(1,2)) CMINMAX0(1,2)=XX
               if(YY<=CMINMAX0(2,1)) CMINMAX0(2,1)=YY
               if(YY>=CMINMAX0(2,2)) CMINMAX0(2,2)=YY
               if(ZZ<=CMINMAX0(3,1)) CMINMAX0(3,1)=ZZ
               if(ZZ>=CMINMAX0(3,2)) CMINMAX0(3,2)=ZZ
	           !thermodynamic parameters
               FS(I, IDNS) = DNS_EOS 
               FS(I, IU)   = E_EOS 
               !
               FS(I, ICP) = nuP
               FS(I,IMAS)=FS(I,IDNS)*h**3

     	       FS(I,IP)=P_EOS
	           FS(I,ICS)=CS_EOS
	           FS(I,IKK)=FS(I,IDNS)*FS(I,ICS)**2
               FS(I,IT) = T_EOS
               FS(I,IG)=1.5d0*FS(I,IKK)*(1.d0-2.d0*FS(I, ICP))/(1.d0+FS(I, ICP))
	           FS(I,ICV)=CV_EOS
               FS(I, IVX) = VELOCITY0
               !do ALF=1,3
	           !   FS(I, IVV(ALF)) = 0.d0 !-98.d0
	           !   FS(I, IVREALV(ALF)) = FS(I, IVV(ALF))
	           !enddo
               !
               FS(I, IHS) = 1.d0*h
             endif
            endif
            !=======================================================================!           
         enddo
      enddo
   enddo

   do I=1, NPT
      do J=1, NSS0
         !
         B_COUNT = mod(J - 1,3) + 1
         N_COUNT = int((J - B_COUNT) / 3) + 1
         VN = 1.d0 / dsqrt(3.d0)
         VB = 1.d0 / dsqrt(2.d0)
         !
         VECTOR_N: select case (N_COUNT)
            case(1) VECTOR_N
               VN1 = [VN, VN, VN]
               VECTOR_B_1: select case (B_COUNT)
                  case(1) VECTOR_B_1
                     VB1 = [-VB ,0.d0, VB]
                  case (2) VECTOR_B_1
                     VB1 = [0.d0 ,-VB, VB]
                  case (3) VECTOR_B_1
                     VB1 = [-VB , VB,0.d0]
                  end select VECTOR_B_1
            case(2) VECTOR_N
               VN1 = [-VN, VN, VN]
               VECTOR_B_2: select case (B_COUNT)
                  case(1) VECTOR_B_2
                     VB1 = [VB ,0.d0, VB]
                  case (2) VECTOR_B_2
                     VB1 = [0.d0 ,-VB, VB]
                  case (3) VECTOR_B_2
                     VB1 = [VB , VB,0.d0]
                  end select VECTOR_B_2
            case(3) VECTOR_N
               VN1 = [VN, -VN, VN]
               VECTOR_B_3: select case (B_COUNT)
                  case(1) VECTOR_B_3
                     VB1 = [-VB ,0.d0, VB]
                  case (2) VECTOR_B_3
                     VB1 = [0.d0 ,VB, VB]
                  case (3) VECTOR_B_3
                     VB1 = [VB , VB,0.d0]
               end select VECTOR_B_3
            case(4) VECTOR_N
               VN1 = [VN, VN, -VN]
               VECTOR_B_4: select case (B_COUNT)
                  case(1) VECTOR_B_4
                     VB1 = [VB ,0.d0, VB]
                  case (2) VECTOR_B_4
                     VB1 = [0.d0 ,VB, VB]
                  case (3) VECTOR_B_4
                     VB1 = [-VB , VB,0.d0]
                  end select VECTOR_B_4
         end select VECTOR_N
         DISL(I,J,JRHOD) = 1.d11
         DISL(I,J,JRHOI) = 6.648d12 !6.3d12    ! ORIGIN 10^12
         DISL(I,J,JVD) = 0.d0
         DISL(I,J,DNBXX) = VN1(1) * VB1(1)
         DISL(I,J,DNBYY) = VN1(2) * VB1(2)
         DISL(I,J,DNBZZ) = VN1(3) * VB1(3)
         DISL(I,J,DNBXY) = 0.5d0 * (VN1(1) * VB1(2) + VN1(2) * VB1(1))
         DISL(I,J,DNBXZ) = 0.5d0 * (VN1(1) * VB1(3) + VN1(3) * VB1(1))
         DISL(I,J,DNBYZ) = 0.5d0 * (VN1(2) * VB1(3) + VN1(3) * VB1(2))
      enddo
   enddo

   SPH_EXIT = 0
   NLIST_EXIT = 0
  
   !do NTS=1,500000
   do NTS=1,NUMBER_STEP
      if(NTS == 1 .or. mod(NTS,10) == 0) then
         call SPHEP_NLIST
      endif
      if (NLIST_EXIT == 1) then
         exit
      endif
      !stop
      
      !do ALF=1,3
      ! do KK=1,2
      !   CMINMAX(ALF,KK)=CMINMAX0(ALF,KK)*dexp(-vepsXYZ(ALF)*TIME)
      ! enddo
      !enddo
      
      call SPHEP_MOVE
      call SPHEP_DISLOC
      if(NTS == 1 .or. mod(NTS,WRITE_STEP) == 0) then
         call SPOUT
      endif

      if(TIME > 0.009d0) then
         call SPOUT
         exit  
      endif        
   enddo
   !
   !
   6 format(1pe16.8,20(e16.8))
   76  format (A14,10(A14))
   write(*,*) "Finish!"
   read(*,*)
   stop
end program SPHEP
