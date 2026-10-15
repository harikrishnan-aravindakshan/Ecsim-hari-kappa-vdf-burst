
//#define __ELECTROSTATIC__
#include "EMfields3D.h"
#include "MyClock.h"
#include "../include/KappaHarrisSolver.h"
#include <complex>
//#include "MaxwellECIMM.h"
extern MyClock *clocks;


long double factorial(int k) {
  if (k == 0) return 1;
  else if (k == 1) return k;
  else return k*factorial(k-1);
}

double besselJ(int alpha, double x) {
  double val = 0;
  int iter_max = 1000;
  double TOL = 1e-16;
  int sign = -1;

  double err;
  for (int k=0; k<iter_max; k++) {
    sign *= -1;
    double v = sign*pow(x/2,2*k+alpha)/(factorial(k)*factorial(alpha+k));
    val += v;
    err = fabs(v);
    if (err < TOL) {
      return val;
    }
  }
  return val;
}



#define NE_MASS 14
/*! constructor */
EMfields3D::EMfields3D(Collective * col, Grid * grid, VirtualTopology3D* vct) {

  case_run = col->getCase();
  scheme = col->getScheme();
  nxc = grid->getNXC();
  nxn = grid->getNXN();
  nyc = grid->getNYC();
  nyn = grid->getNYN();
  nzc = grid->getNZC();
  nzn = grid->getNZN();
  dx = grid->getDX();
  dy = grid->getDY();
  dz = grid->getDZ();
  xStart = grid->getXstart();
  xEnd = grid->getXend();
  yStart = grid->getYstart();
  yEnd = grid->getYend();
  zStart = grid->getZstart();
  zEnd = grid->getZend();
  Lx = col->getLx();
  Ly = col->getLy();
  Lz = col->getLz();
  ns = col->getNs();
  c = col->getC();
  dt = col->getDt();
  th = col->getTh();
  ue0 = col->getU0(0);
  ve0 = col->getV0(0);
  we0 = col->getW0(0);
  x_center = col->getx_center();
  y_center = col->gety_center();
  z_center = col->getz_center();
  L_square = col->getL_square();
  coilD = col->getcoilD();
  coilSpacing = col->getcoilSpacing();
  Cylindrical = col->getCylindrical();

  invVOLn = grid->getInvVOLn();
  invVOLc = grid->getInvVOLc();

  delt = c * th * dt;
  GMREStol = col->getGMREStol();
  SaveHeatFluxTensor = col->getSaveHeatFluxTensor();
  qom = new double[ns];
  uth = new double[ns];
  vth = new double[ns];
  wth = new double[ns];
  u0 = new double[ns];
  v0 = new double[ns];
  w0 = new double[ns];
  u1 = new double[ns];
  v1 = new double[ns];
  w1 = new double[ns];
  uth1 = new double[ns];
  vth1 = new double[ns];
  wth1 = new double[ns];
  for (int i = 0; i < ns; i++) {
    qom[i] = col->getQOM(i);
    uth[i] = col->getUth(i);
    vth[i] = col->getVth(i);
    wth[i] = col->getWth(i);
    u0[i] = col->getU0(i);
    v0[i] = col->getV0(i);
    w0[i] = col->getW0(i);
    u1[i] = col->getU1(i);
    v1[i] = col->getV1(i);
    w1[i] = col->getW1(i);
    uth1[i] = col->getUth1(i);
    vth1[i] = col->getVth1(i);
    wth1[i] = col->getWth1(i);
  }
  bcEMfaceXright = col->getBcEMfaceXright();
  bcEMfaceXleft = col->getBcEMfaceXleft();
  bcEMfaceYright = col->getBcEMfaceYright();
  bcEMfaceYleft = col->getBcEMfaceYleft();
  bcEMfaceZright = col->getBcEMfaceZright();
  bcEMfaceZleft = col->getBcEMfaceZleft();
  // GEM challenge parameters
  B0x = col->getB0x();
  B0y = col->getB0y();
  B0z = col->getB0z();
  // Earth Simulation
  B1x = col->getB1x();
  B1y = col->getB1y();
  B1z = col->getB1z();
  // External magnetic field
  B0x_ext = col->getB0x_ext();
  B0y_ext = col->getB0y_ext();
  B0z_ext = col->getB0z_ext();

  // Initial Electric Field
  E0x = col->getE0x();
  E0y = col->getE0y();
  E0z = col->getE0z();
  // External electric field
  E0x_ext = col->getE0x_ext();
  E0y_ext = col->getE0y_ext();
  E0z_ext = col->getE0z_ext();

  TimeScale = col->getTimeScale();
  delta = col->getDelta();
  Smooth = col->getSmooth();
  Nvolte = col->getNvolte();
  // get the density background for the gem Challange
  rhoINIT   = new double[ns];
  rhoINJECT = new double[ns];
  DriftSpecies = new bool[ns];
  for (int i = 0; i < ns; i++) {
    rhoINIT  [i] = col->getRHOinit(i);
    rhoINJECT[i] = col->getRHOinject(i);
    if ((fabs(col->getW0(i)) != 0) || (fabs(col->getU0(i)) != 0)) // GEM and LHDI
      DriftSpecies[i] = true;
    else
      DriftSpecies[i] = false;
  }
  /*! parameters for GEM challenge */
  FourPI = 16 * atan(1.0);
  /*! Restart */
  restart1 = col->getRestart_status();
  RestartDirName = col->getRestartDirName();
  Case = col->getCase();

  // Define Mass Matrix (It really is a dyadic product of a vector
  mass_matrix = new double[3];
  mass_matrix[0] = 0.0; //1./6.;
  mass_matrix[1] = 1.0; // 2./3.;
  mass_matrix[2] = 0.0; //1./6.;

  Fext = 1;
  Fzro = 1;

  Fpext = false;

  // Custom parameters
  nparam = col->getNparam();
  if (nparam>0) {
    input_param = new double[nparam];
    for (int ip=0; ip<nparam; ip++) input_param[ip] = col->getInputParam(ip);
  }

  u_bulk = col->getUbulk();
  v_bulk = col->getVbulk();
  w_bulk = col->getWbulk();

  times_at_time = new double[10];

  long long memreq = 0;
  int ntn = nxn*nyn*nzn;
  int ntc = nxc*nyc*nzc;
  memreq =   ntn*13 + ns*ntn*4 + ntn + ns*ntn*3 + NE_MASS*ntn*9 + ns*ntn*6 + 6*ntn + ns*ntn
           + ns*ntc + 4*ntc + 3*ntc + 7*ntc + ntn*16;
  memreq *= sizeof(double);

  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) printf("---------------------------------------------------\n"
                        "Memory needed for the fields: %.1f Mb/process\n"
                        "---------------------------------------------------\n", ((double) memreq)/(1024*1024));
   
  Ex = newArr3(double, nxn, nyn, nzn);
  Ey = newArr3(double, nxn, nyn, nzn);
  Ez = newArr3(double, nxn, nyn, nzn);
  Ex_poisson= newArr3(double, nxn, nyn, nzn);
  Ey_poisson= newArr3(double, nxn, nyn, nzn);
  Ez_poisson= newArr3(double, nxn, nyn, nzn);
  Exth = newArr3(double, nxn, nyn, nzn);
  Eyth = newArr3(double, nxn, nyn, nzn);
  Ezth = newArr3(double, nxn, nyn, nzn);
  Bxn = newArr3(double, nxn, nyn, nzn);
  Byn = newArr3(double, nxn, nyn, nzn);
  Bzn = newArr3(double, nxn, nyn, nzn);
  Fpextx = newArr3(double, nxn, nyn, nzn);
  Fpexty = newArr3(double, nxn, nyn, nzn);
  Fpextz = newArr3(double, nxn, nyn, nzn);
  rhon = newArr3(double, nxn, nyn, nzn);
  rhon_ion = newArr3(double, nxn, nyn, nzn);
  //rhoc_avg_ion = newArr3(double, nxc, nyc, nzc);
  //rhoc_avg_ele = newArr3(double, nxc, nyc, nzc);
  rhoc_avg = newArr3(double, nxc, nyc, nzc);
  rhoc_avg_sp = newArr4(double, ns, nxc, nyc, nzc);
  divE_average = newArr3(double, nxc, nyc, nzc);
  divE = newArr3(double, nxc, nyc, nzc);

  rhon_old = newArr3(double, nxn, nyn, nzn);
  rhon_inj = newArr3(double, nxn, nyn, nzn);
  Jxh = newArr3(double, nxn, nyn, nzn);
  Jyh = newArr3(double, nxn, nyn, nzn);
  Jzh = newArr3(double, nxn, nyn, nzn);
  Jxhs = newArr4(double, ns, nxn, nyn, nzn);
  Jyhs = newArr4(double, ns, nxn, nyn, nzn);
  Jzhs = newArr4(double, ns, nxn, nyn, nzn);

  resdiv = newArr4(double, ns, nxc, nyc, nzc);

  rhotilde = newArr4(double, ns, nxn, nyn, nzn);

  divB = newArr3(double, nxn, nyn, nzn);

  Qrem = newArr4(double,ns, nxc, nyc, nzc);

  Jxs = newArr4(double, ns, nxn, nyn, nzn);
  Jys = newArr4(double, ns, nxn, nyn, nzn);
  Jzs = newArr4(double, ns, nxn, nyn, nzn);
  EFxs = newArr4(double, ns, nxn, nyn, nzn);
  EFys = newArr4(double, ns, nxn, nyn, nzn);
  EFzs = newArr4(double, ns, nxn, nyn, nzn);

  if (col->getSaveHeatFluxTensor()) {
    Qxxxs = newArr4(double, ns, nxn, nyn, nzn);
    Qxxys = newArr4(double, ns, nxn, nyn, nzn);
    Qxyys = newArr4(double, ns, nxn, nyn, nzn);
    Qxzzs = newArr4(double, ns, nxn, nyn, nzn);
    Qyyys = newArr4(double, ns, nxn, nyn, nzn);
    Qyzzs = newArr4(double, ns, nxn, nyn, nzn);
    Qzzzs = newArr4(double, ns, nxn, nyn, nzn);
    Qxyzs = newArr4(double, ns, nxn, nyn, nzn);
    Qxxzs = newArr4(double, ns, nxn, nyn, nzn);
    Qyyzs = newArr4(double, ns, nxn, nyn, nzn);
  }

  Mxx = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Mxy = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Mxz = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Myx = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Myy = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Myz = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Mzx = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Mzy = newArr4(double, NE_MASS, nxn, nyn, nzn);
  Mzz = newArr4(double, NE_MASS, nxn, nyn, nzn);

  pXXsn = newArr4(double, ns, nxn, nyn, nzn);
  pXYsn = newArr4(double, ns, nxn, nyn, nzn);
  pXZsn = newArr4(double, ns, nxn, nyn, nzn);
  pYYsn = newArr4(double, ns, nxn, nyn, nzn);
  pYZsn = newArr4(double, ns, nxn, nyn, nzn);
  pZZsn = newArr4(double, ns, nxn, nyn, nzn);

  Phic = newArr3(double, nxc, nyc, nzc);
  phiGauss  = newArr3(double, nxc, nyc, nzc);
  gaussRhs  = newArr3(double, nxc, nyc, nzc);
  rhoeGauss = newArr3(double, nxn, nyn, nzn);
  eqValue(0.0, phiGauss, nxc, nyc, nzc);
  eqValue(0.0, gaussRhs, nxc, nyc, nzc);
  eqValue(0.0, rhoeGauss, nxn, nyn, nzn);

  // External imposed fields
  Bx_ext = newArr3(double,nxn,nyn,nzn);
  By_ext = newArr3(double,nxn,nyn,nzn);
  Bz_ext = newArr3(double,nxn,nyn,nzn);
  Bxc_ext = newArr3(double,nxc,nyc,nzc);
  Byc_ext = newArr3(double,nxc,nyc,nzc);
  Bzc_ext = newArr3(double,nxc,nyc,nzc);
  Ex_ext = newArr3(double,nxn,nyn,nzn);
  Ey_ext = newArr3(double,nxn,nyn,nzn);
  Ez_ext = newArr3(double,nxn,nyn,nzn);
  // involving species
  rhons = newArr4(double, ns, nxn, nyn, nzn);
  rhocs = newArr4(double, ns, nxc, nyc, nzc);
  //rhocs0 = newArr4(double, ns, nxc, nyc, nzc);
  Nns   = newArr4(double, ns, nxn, nyn, nzn);
  // arrays allocation: central points 
  Bxc = newArr3(double, nxc, nyc, nzc);
  Byc = newArr3(double, nxc, nyc, nzc);
  Bzc = newArr3(double, nxc, nyc, nzc);
  rhoc = newArr3(double, nxc, nyc, nzc);

  // arrays allocation: reference state
  Ex_rs = newArr3(double, nxn, nyn, nzn);
  Ey_rs = newArr3(double, nxn, nyn, nzn);
  Ez_rs = newArr3(double, nxn, nyn, nzn);
  Bx_rs = newArr3(double, nxn, nyn, nzn);
  By_rs = newArr3(double, nxn, nyn, nzn);
  Bz_rs = newArr3(double, nxn, nyn, nzn);
  Bxc_rs = newArr3(double, nxc, nyc, nzc);
  Byc_rs = newArr3(double, nxc, nyc, nzc);
  Bzc_rs = newArr3(double, nxc, nyc, nzc);
  rhons_rs = newArr4(double, ns, nxn, nyn, nzn);
  rhocs_rs = newArr4(double, ns, nxc, nyc, nzc);
  Jxs_rs = newArr4(double, ns, nxn, nyn, nzn);
  Jys_rs = newArr4(double, ns, nxn, nyn, nzn);
  Jzs_rs = newArr4(double, ns, nxn, nyn, nzn);
  pXXsn_rs = newArr4(double, ns, nxn, nyn, nzn);
  pYYsn_rs = newArr4(double, ns, nxn, nyn, nzn);
  pZZsn_rs = newArr4(double, ns, nxn, nyn, nzn);

  // temporary arrays
  tempXC = newArr3(double, nxc, nyc, nzc);
  tempYC = newArr3(double, nxc, nyc, nzc);
  tempZC = newArr3(double, nxc, nyc, nzc);
  // temporary arrays
  tempXC2 = newArr3(double, nxc, nyc, nzc);
  tempYC2 = newArr3(double, nxc, nyc, nzc);
  tempZC2 = newArr3(double, nxc, nyc, nzc);

  tempXN = newArr3(double, nxn, nyn, nzn);
  tempYN = newArr3(double, nxn, nyn, nzn);
  tempZN = newArr3(double, nxn, nyn, nzn);
  tempC = newArr3(double, nxc, nyc, nzc);
  tempX = newArr3(double, nxn, nyn, nzn);
  tempY = newArr3(double, nxn, nyn, nzn);
  tempZ = newArr3(double, nxn, nyn, nzn);
  temp2X = newArr3(double, nxn, nyn, nzn);
  temp2Y = newArr3(double, nxn, nyn, nzn);
  temp2Z = newArr3(double, nxn, nyn, nzn);
  temp3X = newArr3(double, nxn, nyn, nzn);
  temp3Y = newArr3(double, nxn, nyn, nzn);
  temp3Z = newArr3(double, nxn, nyn, nzn);
  imageX = newArr3(double, nxn, nyn, nzn);
  imageY = newArr3(double, nxn, nyn, nzn);
  imageZ = newArr3(double, nxn, nyn, nzn);
  vectX = newArr3(double, nxn, nyn, nzn);
  vectY = newArr3(double, nxn, nyn, nzn);
  vectZ = newArr3(double, nxn, nyn, nzn);
  arr = newArr3(double,nxn,nyn,nzn);

  zeroCurrent = (col->getZeroCurrent() == 1 ? 1 : 0);
  Jx_ext = newArr3(double, nxn, nyn, nzn);
  Jy_ext = newArr3(double, nxn, nyn, nzn);
  Jz_ext = newArr3(double, nxn, nyn, nzn);

/*
  damping = 0;
  if (col->getCase() == "Dipole" ||
      col->getCase() == "AnnularHarris" ||
      col->getCase() == "TwoCoils" ||
      col->getCase() == "SixCoils" ||
      col->getCase() == "PicketFence" ||
      col->getCase() == "ClosedPicketFence" ||
      col->getCase() == "ClosedMirror" ||
      col->getCase() == "InfinityMirror" ||
      col->getCase() == "FluxRope" ||
      col->getCase() == "Mirror" ||
      col->getCase() == "pulse" ||
      col->getCase() == "GEMNoVelShear" ||
      col->getCase() == "GEM" ||
    col->getCase() == "Discontinuity" ||
    col->getCase() == "ForceFree" ||
      col->getCase() == "MHDUCLA") {
    if (col->getLambdaDamping() == "yes") {
      //Lambda = newArr3(double, nxn, nyn, nzn);
      //LambdaC = newArr3(double, nxc, nyc, nzc);
      damping = 1;
    }
  }
  */
  damping = 0;
  /*
   * getLambdaDamping() == "zero"
   * means it replaces the Maxwell equations with E=0 in the Region
   * where Lambda>Lambda_treshold
   * SET damping = -1
   *
   * getLambdaDamping() == "yes"
   * means it does a proper damping by introducing a - Lambda E term in the
   * Ampere's law that will damp E
   * SET damping = 1
   *
   * For no damping SET damping=0
   */
  if (col->getLambdaDamping() == "zero" || col->getLambdaDamping() == "yes" || col->getLambdaDamping() == "piston" )
        damping = 1;

  Lambda = newArr3(double, nxn, nyn, nzn);
  LambdaC = newArr3(double, nxc, nyc, nzc);
  Mask = newArr3(double, nxn, nyn, nzn);
  MaskC = newArr3(double, nxc, nyc, nzc);

  // Set to zero all the memory allocated
  setAllzero();
  Eenergy = 0;
  Benergy = 0;
  EenergyRemoved = 0;


  // Set Lambda_treshold
  Lambda_treshold = 1e-3;

  //////////////////////////////////////////////////////
  //
  //  Test
  //
  if (col->getCase() == "TestAll") {
    testCurl(grid, 0);
    testCurl(grid, 1);
    testDivergence(grid,0);
    testDivergence(grid,1);
    testGradient(grid,0);
    testGradient(grid,1);
    testDivCurl(grid, vct,0);
    testDivCurl(grid, vct,1);
    testCurlGrad(grid, vct,0);
    testCurlGrad(grid, vct,1);
    testLaplacian(grid, vct,1);
    testLaplacian(grid, vct,0);
    exit(0);
  }

  // Helper arrays for special cases
  if (col->getCase() == "ForcedDynamo") {
    aaFourier = newArr2(std::complex<double>, 6, 3); // 6 modes + 3 directions
    daaF      = newArr2(std::complex<double>, 6, 3);
  }

}

void EMfields3D::setAllzero()
{
   Fext = 1;
   Fzro = 1;
   eqValue(0.0, Ex, nxn, nyn, nzn);
   eqValue(0.0, Ey, nxn, nyn, nzn);
   eqValue(0.0, Ez, nxn, nyn, nzn);
   eqValue(0.0, Ex_poisson, nxn, nyn, nzn);
   eqValue(0.0, Ey_poisson, nxn, nyn, nzn);
   eqValue(0.0, Ez_poisson, nxn, nyn, nzn);
   eqValue(0.0, Exth, nxn, nyn, nzn);
   eqValue(0.0, Eyth, nxn, nyn, nzn);
   eqValue(0.0, Ezth, nxn, nyn, nzn);
   eqValue(0.0, Bxn, nxn, nyn, nzn);
   eqValue(0.0, Byn, nxn, nyn, nzn);
   eqValue(0.0, Bzn, nxn, nyn, nzn);
   eqValue(0.0, rhon, nxn, nyn, nzn);
   eqValue(0.0, rhon_ion, nxn, nyn, nzn);

   eqValue(0.0, rhon_old, nxn, nyn, nzn);
   eqValue(0.0, rhon_inj, nxn, nyn, nzn);
   eqValue(0.0, Jxh, nxn, nyn, nzn);
   eqValue(0.0, Jyh, nxn, nyn, nzn);
   eqValue(0.0, Jzh, nxn, nyn, nzn);
   eqValue(0.0, Jxhs, ns, nxn, nyn, nzn);
   eqValue(0.0, Jyhs, ns, nxn, nyn, nzn);
   eqValue(0.0, Jzhs, ns, nxn, nyn, nzn);


   eqValue(0.0, divB, nxn, nyn, nzn);
   eqValue(0.0, rhotilde, ns, nxn, nyn, nzn);
   eqValue(0.0, Jxs, ns, nxn, nyn, nzn);
   eqValue(0.0, Jys, ns, nxn, nyn, nzn);
   eqValue(0.0, Jzs, ns, nxn, nyn, nzn);
   eqValue(0.0, EFxs, ns, nxn, nyn, nzn);
   eqValue(0.0, EFys, ns, nxn, nyn, nzn);
   eqValue(0.0, EFzs, ns, nxn, nyn, nzn);
   if (SaveHeatFluxTensor) {
    eqValue(0.0, Qxxxs, ns, nxn, nyn, nzn);
    eqValue(0.0, Qxxys, ns, nxn, nyn, nzn); 
    eqValue(0.0, Qxyys, ns, nxn, nyn, nzn);  
    eqValue(0.0, Qxzzs, ns, nxn, nyn, nzn);
    eqValue(0.0, Qyyys, ns, nxn, nyn, nzn);
    eqValue(0.0, Qyzzs, ns, nxn, nyn, nzn);
    eqValue(0.0, Qzzzs, ns, nxn, nyn, nzn);
    eqValue(0.0, Qxyzs, ns, nxn, nyn, nzn);
    eqValue(0.0, Qxxzs, ns, nxn, nyn, nzn);
    eqValue(0.0, Qyyzs, ns, nxn, nyn, nzn);
   }
   eqValue(0.0, Mxx, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Mxy, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Mxz, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Myx, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Myy, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Myz, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Mzx, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Mzy, NE_MASS, nxn, nyn, nzn);
   eqValue(0.0, Mzz, NE_MASS, nxn, nyn, nzn);

   eqValue(0.0, pXXsn, ns, nxn, nyn, nzn);
   eqValue(0.0, pXYsn, ns, nxn, nyn, nzn);
   eqValue(0.0, pXZsn, ns, nxn, nyn, nzn);
   eqValue(0.0, pYYsn, ns, nxn, nyn, nzn);
   eqValue(0.0, pYZsn, ns, nxn, nyn, nzn);
   eqValue(0.0, pZZsn, ns, nxn, nyn, nzn);

   eqValue(0.0, Phic, nxc, nyc, nzc);

   eqValue(0.0, Bx_ext, nxn, nyn, nzn);
   eqValue(0.0, By_ext, nxn, nyn, nzn);
   eqValue(0.0, Bz_ext, nxn, nyn, nzn);
   eqValue(0.0, Bxc_ext, nxc, nyc, nzc);
   eqValue(0.0, Byc_ext, nxc, nyc, nzc);
   eqValue(0.0, Bzc_ext, nxc, nyc, nzc);
   eqValue(0.0, Ex_ext, nxn, nyn, nzn);
   eqValue(0.0, Ey_ext, nxn, nyn, nzn);
   eqValue(0.0, Ez_ext, nxn, nyn, nzn);

   eqValue(0.0,rhons, ns, nxn, nyn, nzn);
   eqValue(0.0,rhocs, ns, nxc, nyc, nzc);
   eqValue(0.0,Nns, ns, nxn, nyn, nzn);
   eqValue(0.0,Qrem,ns, nxc, nyc, nzc);

   eqValue(0.0, resdiv, ns, nxc, nyc, nzc);
   eqValue(0.0, divE_average, nxc, nyc, nzc);
   eqValue(0.0, divE, nxc, nyc, nzc);
   eqValue(0.0, rhoc_avg, nxc, nyc, nzc);
   //eqValue(0.0, rhoc_avg_ele, nxc, nyc, nzc);
   //eqValue(0.0, rhoc_avg_ion, nxc, nyc, nzc);
   eqValue(0.0, rhoc_avg_sp, ns, nxc, nyc, nzc);

   eqValue(0.0, Bxc, nxc, nyc, nzc);
   eqValue(0.0, Byc, nxc, nyc, nzc);
   eqValue(0.0, Bzc, nxc, nyc, nzc);
   eqValue(0.0, rhoc, nxc, nyc, nzc);

   eqValue(0.0, tempXC, nxc, nyc, nzc);
   eqValue(0.0, tempYC, nxc, nyc, nzc);
   eqValue(0.0, tempZC, nxc, nyc, nzc);
   eqValue(0.0, tempXN, nxn, nyn, nzn);
   eqValue(0.0, tempYN, nxn, nyn, nzn);
   eqValue(0.0, tempZN, nxn, nyn, nzn);
   eqValue(0.0, tempC, nxc, nyc, nzc);
   eqValue(0.0, tempX, nxn, nyn, nzn);
   eqValue(0.0, tempY, nxn, nyn, nzn);
   eqValue(0.0, tempZ, nxn, nyn, nzn);
   eqValue(0.0, temp2X, nxn, nyn, nzn);
   eqValue(0.0, temp2Y, nxn, nyn, nzn);
   eqValue(0.0, temp2Z, nxn, nyn, nzn);
   eqValue(0.0, temp3X, nxn, nyn, nzn);
   eqValue(0.0, temp3Y, nxn, nyn, nzn);
   eqValue(0.0, temp3Z, nxn, nyn, nzn);
   eqValue(0.0, imageX, nxn, nyn, nzn);
   eqValue(0.0, imageY, nxn, nyn, nzn);
   eqValue(0.0, imageZ, nxn, nyn, nzn);
   eqValue(0.0, vectX, nxn, nyn, nzn);
   eqValue(0.0, vectY, nxn, nyn, nzn);
   eqValue(0.0, vectZ, nxn, nyn, nzn);
   eqValue(0.0, arr, nxn, nyn, nzn);

   eqValue(0.0, Jx_ext, nxn, nyn, nzn);
   eqValue(0.0, Jy_ext, nxn, nyn, nzn);
   eqValue(0.0, Jz_ext, nxn, nyn, nzn);

   if (damping != 0) {
     eqValue(0.0, Lambda, nxn, nyn, nzn);
     eqValue(0.0, LambdaC, nxc, nyc, nzc);
   }
}

void EMfields3D::fixGhostB() {

  if (Cylindrical == 1) {
    if (xStart == 0) {
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          Bxc[0][j][k] = -Bxc[1][j][k];
          Byc[0][j][k] = Byc[1][j][k];
          Bzc[0][j][k] = -Bzc[1][j][k];
        }
    }
    if (xEnd == Lx) {
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          Bxc[nxc-1][j][k] = Bxc[nxc-2][j][k];
          Byc[nxc-1][j][k] = Byc[nxc-2][j][k];
          Bzc[nxc-1][j][k] = Bzc[nxc-2][j][k];
        }
    }
  }
}

void EMfields3D::CurrentFromAmpere(VirtualTopology3D * vct, Collective *col, Grid* grid) {
   // all current is on electrons, calculated from Ampere's law
   // It sets teh current of species is_Ampere so that the total current
  // agrees with Ampere's law

  // Assumes electrons are the species compensating the current
  int is_Ampere = 0;

  // calculate the electron current from curl(B)
  // communicate ghost
   // communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
   // communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
   // communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

  eqValue(0.0,tempXN,nxn,nyn,nzn);
    eqValue(0.0,tempYN,nxn,nyn,nzn);
    eqValue(0.0,tempZN,nxn,nyn,nzn);

    if (Cylindrical)
         grid->curlC2N_cyl(tempXN, tempYN, tempZN, Bxc, Byc, Bzc);
    else
         grid->curlC2N(tempXN, tempYN, tempZN, Bxc, Byc, Bzc);

    communicateNodeBC(nxn, nyn, nzn, tempXN, 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, tempYN, 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, tempZN, 2, 2, 2, 2, 2, 2, vct);
    for (int is=0; is < ns; is++) {
      eqValue(0.0,Jxs,is,nxn,nyn,nzn);
      eqValue(0.0,Jys,is,nxn,nyn,nzn);
      eqValue(0.0,Jzs,is,nxn,nyn,nzn);
    }
    //collapse_species(-1.0, Jxs, ns, nxn, nyn, nzn, is_Ampere);
    //collapse_species(-1.0, Jys, ns, nxn, nyn, nzn, is_Ampere);
    //collapse_species(-1.0, Jzs, ns, nxn, nyn, nzn, is_Ampere);
    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++)
          for (int is=0; is < ns; is++) {  // electrons are species 0
          Jxs[is][i][j][k] += u0[is] * c*tempXN[i][j][k]/FourPI; // ion species is species 1
          Jys[is][i][j][k] += v0[is] * c*tempYN[i][j][k]/FourPI; // ion species is species 1
          Jzs[is][i][j][k] += w0[is] * c*tempZN[i][j][k]/FourPI; // ion species is species 1

        }

}

/* Prepare the memory for E calculation */
void EMfields3D::startEcalc(VirtualTopology3D * vct, Collective *col, Grid* grid) {
  if (vct->getCartesian_rank() == 0)
    cout << "*** E CALCULATION ***" << endl;
}

void EMfields3D::endEcalc(double* xkrylov, VirtualTopology3D * vct, Collective *col, Grid* grid)
{
  #ifdef __PROFILING__
  clocks->start(14);
  #endif

  // move from krylov space to physical space
  solver2phys(Exth, Eyth, Ezth, xkrylov, nxn, nyn, nzn);


  /*
  if (col->getCase() == "GEM" || col->getCase() == "Discontinuity" ||col->getCase() == "ForceFree" || col->getCase() == "MHDUCLA") {
    //do nothing
  } else{
    applySmoothing(Ex,Ey,Ez, nxn, nyn, nzn, vct, col);
  }

  */

  /*
  // Set reference values (e.g. for MHD, in buffer zone)
  if (col->getCase() == "GEM" || col->getCase() == "MHDUCLA") {
  if (damping == 1) {
  weight_avg(Ex,Lambda,Ex_rs,nxn,nyn,nzn);
  weight_avg(Ey,Lambda,Ey_rs,nxn,nyn,nzn);
  weight_avg(Ez,Lambda,Ez_rs,nxn,nyn,nzn);

  weight_avg(Exth,Lambda,Ex_rs,nxn,nyn,nzn);
  weight_avg(Eyth,Lambda,Ey_rs,nxn,nyn,nzn);
  weight_avg(Ezth,Lambda,Ez_rs,nxn,nyn,nzn);

  weight_avg(Bxn,Lambda,Bx_rs,nxn,nyn,nzn);
  weight_avg(Byn,Lambda,By_rs,nxn,nyn,nzn);
  weight_avg(Bzn,Lambda,Bz_rs,nxn,nyn,nzn);

  grid->interpN2C(imageEX,Bx_rs);
  grid->interpN2C(imageEY,By_rs);
  grid->interpN2C(imageEZ,Bz_rs);
  weight_avg(Bxc,LambdaC,imageEX,nxc,nyc,nzc);
  weight_avg(Byc,LambdaC,imageEY,nxc,nyc,nzc);
  weight_avg(Bzc,LambdaC,imageEZ,nxc,nyc,nzc);
  }
  }
  */

  // communicate so the interpolation can have good values
  communicateNodeBC(nxn, nyn, nzn, Exth, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Eyth, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ezth, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  addscale(1.0 / th, -(1.0 - th) / th, Ex, Exth, nxn, nyn, nzn);
  addscale(1.0 / th, -(1.0 - th) / th, Ey, Eyth, nxn, nyn, nzn);
  addscale(1.0 / th, -(1.0 - th) / th, Ez, Ezth, nxn, nyn, nzn);


  communicateNodeBC(nxn, nyn, nzn, Ex, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ey, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ez, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  #ifdef __PROFILING__
  clocks->stop(14);
  #endif
}

void EMfields3D::startPoissonCorrection(VirtualTopology3D * vct, Collective *col, Grid* grid) {
  if (vct->getCartesian_rank() == 0)
    cout << "*** POISSON SOLVER ***" << endl;
    //cout << "*** DIVERGENCE CLEANNING ***" << endl;
}

// OLD VERSION
//void EMfields3D::endPoissonCorrection(double* xkrylov, VirtualTopology3D * vct, Collective *col, Grid* grid)
//{
//  // Potential phi:
//  solver2phys(tempC, xkrylov, nxc, nyc, nzc); 
//
//  // Correction to the electric field:
//  communicateCenterBC(nxc, nyc, nzc, tempC, 2, 2, 2, 2, 2, 2, vct);
//
//  // calculate the gradient
//  if (Cylindrical) grid->gradC2N_cyl(tempX, tempY, tempZ, tempC);
//  else             grid->gradC2N(tempX, tempY, tempZ, tempC);
//
//  // Boundary conditions: dE/dx = 0 dE/dy = 0 dE/dz = 0
//  EMfields3D::BC_E_Poisson(vct,  tempX, tempY, tempZ);
//  communicateNodeBC(nxn, nyn, nzn, tempX, 2,2,2,2,2,2, vct);
//  communicateNodeBC(nxn, nyn, nzn, tempY, 2,2,2,2,2,2, vct);
//  communicateNodeBC(nxn, nyn, nzn, tempZ, 2,2,2,2,2,2, vct);
//
//
//  addscale(-1, Ex_poisson, tempX, nxn, nyn, nzn);
//  addscale(-1, Ey_poisson, tempY, nxn, nyn, nzn);
//  addscale(-1, Ez_poisson, tempZ, nxn, nyn, nzn);
//
//  sub(Ex, tempX, nxn, nyn, nzn);
//  sub(Ey, tempY, nxn, nyn, nzn);
//  sub(Ez, tempZ, nxn, nyn, nzn);
//  //communicateNodeBC(nxn, nyn, nzn, Ex, 2,2,2,2,2,2, vct);
//  //communicateNodeBC(nxn, nyn, nzn, Ey, 2,2,2,2,2,2, vct);
//  //communicateNodeBC(nxn, nyn, nzn, Ez, 2,2,2,2,2,2, vct);
//  //communicateNodeBC(nxn, nyn, nzn, Ex_poisson, 2,2,2,2,2,2, vct);
//  //communicateNodeBC(nxn, nyn, nzn, Ey_poisson, 2,2,2,2,2,2, vct);
//  //communicateNodeBC(nxn, nyn, nzn, Ez_poisson, 2,2,2,2,2,2, vct);
//
//}

void EMfields3D::endPoissonCorrection(double* xkrylov, VirtualTopology3D * vct, Collective *col, Grid* grid)
{
  // Potential phi:
  solver2phys(Phic, xkrylov, nxc, nyc, nzc); 
  communicateCenterBC(nxc, nyc, nzc, Phic, 2, 2, 2, 2, 2, 2, vct);
}


/*! Calculate Electric field with the implicit solver: the Maxwell solver method is called here */
void EMfields3D::calculateE(Grid * grid, VirtualTopology3D * vct, Collective *col) {
  if (vct->getCartesian_rank() == 0)
    cout << "*** E CALCULATION ***" << endl;

  int dim = 3*(nxn - 2) * (nyn - 2) * (nzn - 2);

  double *xkrylov = new double[dim];  
  double *bkrylov = new double[dim];  

  // set to zero all the stuff 
  eqValue(0.0, xkrylov, dim);
  eqValue(0.0, bkrylov, dim);

  if (vct->getCartesian_rank() == 0)
    cout << "*** MAXWELL SOLVER ***" << endl;
  // prepare the source 
  MaxwellSource(bkrylov, grid, vct, col);
  phys2solver(xkrylov, Ex, Ey, Ez, nxn, nyn, nzn);
  // solver
  GMRES(&Field::MaxwellImage, xkrylov, dim, bkrylov, 20, col->getNiterGMRES(), GMREStol, grid, vct, col, this);

  endEcalc(xkrylov, vct, col, grid);

  // deallocate temporary arrays
  delete[]xkrylov;
  delete[]bkrylov;
}

/*! Calculate sorgent for Maxwell solver */
void EMfields3D::MaxwellSource(double *bkrylov, Grid * grid, VirtualTopology3D * vct, Collective *col) {
  #ifdef __PROFILING__
  clocks->start(11);
  #endif

  /////////////////////////////////////
  double cthdt = c*th*dt;
  double weight_curlcurl = 0.5;
  if (col->getRemoveDivE() == "no") weight_curlcurl = 1.0;
  if (col->getRemoveDivE() == "ipic") weight_curlcurl = 0.0;

  bool fare;

  // Valid for the case with second order formulation
  communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

  if (Cylindrical)
    grid->curlC2N_cyl(temp2X, temp2Y, temp2Z, Bxc, Byc, Bzc);
  else
    grid->curlC2N(temp2X, temp2Y, temp2Z, Bxc, Byc, Bzc);

  // /* --------------------------------------------------------- */
  // /* Section adding the external field in the Lagrangian frame */
  // /* --------------------------------------------------------- */
  // if (col->getLagrangian() == 1 && col->getCase()=="Dipole") {
  //   // USE tempXC,tempYC,tempZC to save v x Bd
  //   for (int i=0; i<nxc-0; i++)
  //     for (int j=0; j<nyc-0; j++) 
  //       for (int k=0; k<nzc-0; k++) {
  //         double vxB[3];
  //         cross_product(u_bulk,v_bulk,w_bulk,Bxc_ext[i][j][k],Byc_ext[i][j][k],Bzc_ext[i][j][k],vxB);
  //         tempXC[i][j][k] = -vxB[0];
  //         tempYC[i][j][k] = -vxB[1];
  //         tempZC[i][j][k] = -vxB[2];
  //       }

  //   // Calculate the curl (v x Bd)
  //   communicateCenterBC(nxc, nyc, nzc, tempXC, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  //   communicateCenterBC(nxc, nyc, nzc, tempYC, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  //   communicateCenterBC(nxc, nyc, nzc, tempZC, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  //   if (Cylindrical)
  //     grid->curlC2N_cyl(temp3X, temp3Y, temp3Z, tempXC, tempYC, tempZC);
  //   else
  //     grid->curlC2N(temp3X, temp3Y, temp3Z, tempXC, tempYC, tempZC);

  //   for (int i=0; i<nxn-0; i++)
  //     for (int j=0; j<nyn-0; j++) 
  //       for (int k=0; k<nzn-0; k++) {
  //         double vxT[3];
  //         cross_product(u_bulk,v_bulk,w_bulk,temp3X[i][j][k],temp3Y[i][j][k],temp3Z[i][j][k],vxT);
  //         temp2X[i][j][k] += vxT[0];
  //         temp2Y[i][j][k] += vxT[1];
  //         temp2Z[i][j][k] += vxT[2];
  //       }

  if (col->getAddExternalCurlB()) {
    // -- dipole SOURCE version using J_ext
    if (vct->getCartesian_rank() == 0)
      cout << "*** Add contribution to the Curl of B_ext to Maxwell Source ***" << endl;
    communicateCenterBC(nxc, nyc, nzc, Bxc_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    if (Cylindrical)
      grid->curlC2N_cyl(Jx_ext, Jy_ext, Jz_ext, Bxc_ext, Byc_ext, Bzc_ext);
    else
      grid->curlC2N(Jx_ext, Jy_ext, Jz_ext, Bxc_ext, Byc_ext, Bzc_ext);
      // The sing below was 1, I tested -1 that seems to make more sense when one has to remove the actual current present when the field is external
      addscale(1.0,temp2X,Jx_ext,nxn,nyn,nzn);
      addscale(1.0,temp2Y,Jy_ext,nxn,nyn,nzn);
      addscale(1.0,temp2Z,Jz_ext,nxn,nyn,nzn);
      //   // -- end of dipole SOURCE version using J_ext
  }


  // Damping by actual damping of the fields
  // This removes the source of Curl B in the Coulomb law in the region of Lambda
  /*
  if (damping==1) {
    addprod(temp2X, -1.0, Lambda, nxn, nyn, nzn);
    addprod(temp2Y, -1.0, Lambda, nxn, nyn, nzn);
    addprod(temp2Z, -1.0, Lambda, nxn, nyn, nzn);
  }
  */

  // }

  // New way of smoothing
  // applySmoothing(Jxh,Jyh,Jzh, nxn, nyn, nzn, vct, col);
  //
  // Energy Conserving Smoohting
  //
  communicateNodeBC(nxn, nyn, nzn, Jxh, 2, 2, 2, 2, 2, 2, vct);
  communicateNodeBC(nxn, nyn, nzn, Jyh, 2, 2, 2, 2, 2, 2, vct);
  communicateNodeBC(nxn, nyn, nzn, Jzh, 2, 2, 2, 2, 2, 2, vct);
  applySmoothing(Jxh,Jyh,Jzh, nxn, nyn, nzn, vct, col);

  for (int i=0; i<nxn-0; i++)
    for (int j=0; j<nyn-0; j++) 
      for (int k=0; k<nzn-0; k++) {
         double Jx_tot = Jxh[i][j][k] + zeroCurrent*Jx_ext[i][j][k];
         double Jy_tot = Jyh[i][j][k] + zeroCurrent*Jy_ext[i][j][k];
         double Jz_tot = Jzh[i][j][k] + zeroCurrent*Jz_ext[i][j][k];
         temp3X[i][j][k] = Jxh[i][j][k]*grid->getInvVOLn(i,j,k);
         temp3Y[i][j][k] = Jyh[i][j][k]*grid->getInvVOLn(i,j,k);
         temp3Z[i][j][k] = Jzh[i][j][k]*grid->getInvVOLn(i,j,k);
         tempX[i][j][k] = th*dt*(c*temp2X[i][j][k] - FourPI*Jx_tot*grid->getInvVOLn(i,j,k));
         tempY[i][j][k] = th*dt*(c*temp2Y[i][j][k] - FourPI*Jy_tot*grid->getInvVOLn(i,j,k));
         tempZ[i][j][k] = th*dt*(c*temp2Z[i][j][k] - FourPI*Jz_tot*grid->getInvVOLn(i,j,k));
      }

  communicateNodeBC(nxn, nyn, nzn, temp3X, 2, 2, 2, 2, 2, 2, vct);
  communicateNodeBC(nxn, nyn, nzn, temp3Y, 2, 2, 2, 2, 2, 2, vct);
  communicateNodeBC(nxn, nyn, nzn, temp3Z, 2, 2, 2, 2, 2, 2, vct);

  if (col->getRemoveDivE() == "ipic") {
    //
    //  Add smoothed grad(4pi rhoc)
    //

    //cout << rhoc[2][2][1] << "rho"<<endl;
    grid->interpN2C(rhoc, rhon);
    communicateCenterBC(nxc, nyc, nzc, rhoc, 2, 2, 2, 2, 2, 2, vct);

    if (Cylindrical) grid->divN2C_cyl(tempC, temp3X, temp3Y, temp3Z);
    else grid->divN2C(tempC, temp3X, temp3Y, temp3Z);
    communicateCenterBC(nxc, nyc, nzc, tempC, 2, 2, 2, 2, 2, 2, vct);

    scale(tempC, (1.0 - weight_curlcurl)*FourPI*th*dt, nxc, nyc, nzc);
    //cout << FourPI*th*dt << "    "<< FourPI<< "    "<< th << "    "<<dt <<endl;
    //cout << norm2P(tempC,nxc,nyc,nzc)<< endl;

    addscale(-(1.0 - weight_curlcurl)*FourPI, tempC, rhoc, nxc, nyc, nzc);

    if (col->getSmoothType() == "directional")
      applySmoothing_dir(tempC, nxc, nyc,  nzc, vct, col, -1,col->getSmooth());
    else
      applySmoothing(tempC, nxc, nyc,  nzc, vct, col, -1,col->getSmooth());
    communicateCenterBC(nxc, nyc, nzc, tempC, 1, 1, 1, 1, 1, 1, vct);
    if (Cylindrical)  grid->gradC2N_cyl(temp2X, temp2Y, temp2Z, tempC);
    else grid->gradC2N(temp2X, temp2Y, temp2Z, tempC);
    addscale(cthdt*cthdt, tempX, temp2X, nxn, nyn, nzn);
    addscale(cthdt*cthdt, tempY, temp2Y, nxn, nyn, nzn);
    addscale(cthdt*cthdt, tempZ, temp2Z, nxn, nyn, nzn);
  }

  addscale(1, tempX, Ex, nxn, nyn, nzn);
  addscale(1, tempY, Ey, nxn, nyn, nzn);
  addscale(1, tempZ, Ez, nxn, nyn, nzn);

  if (col->getAddExternalCurlE()) {
    if (Cylindrical) {
      grid->lapN2N_cyl(temp2X, temp2Y, temp2Z, Ex_ext, Ey_ext, Ez_ext, vct);
    }
    else {
      grid->lapN2N(temp2X, Ex_ext, vct);
      grid->lapN2N(temp2Y, Ey_ext, vct);
      grid->lapN2N(temp2Z, Ez_ext, vct);
    }

    //
    //   Add contribution of Eext to the changes in B
    //
    addscale(cthdt*cthdt, tempX, temp2X, nxn, nyn, nzn);
    addscale(cthdt*cthdt, tempY, temp2Y, nxn, nyn, nzn);
    addscale(cthdt*cthdt, tempZ, temp2Z, nxn, nyn, nzn);
  }
  // Poisson correction
  if (col->getPoissonCorrection() == "yes" and PCnonzero==true) {
    // calculate the gradient
    if (Cylindrical) grid->gradC2N_cyl(temp2X, temp2Y, temp2Z, Phic);
    else             grid->gradC2N(temp2X, temp2Y, temp2Z, Phic);
    BC_E_Poisson(vct,  temp2X, temp2Y, temp2Z);
    addscale(-th, tempX, temp2X, nxn, nyn, nzn);  
    addscale(-th, tempY, temp2Y, nxn, nyn, nzn);  
    addscale(-th, tempZ, temp2Z, nxn, nyn, nzn);  
  }

  // Langdon correction (simpler alternative to divergence cleaning). 
  // A.B. Lagndon. CPC 70 447-450 (1992)
  if (col->getLangdonCorrection() != 0) {
    double d = col->getLangdonCorrection();
    if (vct->getCartesian_rank() == 0) printf("--> Langdon correction\n");
    if (Cylindrical) grid->divN2C_cyl(tempC, Ex, Ey, Ez);
    else             grid->divN2C(tempC, Ex, Ey, Ez);

    grid->interpN2C(rhoc, rhon);
    communicateCenterBC(nxc, nyc, nzc, rhoc, 2, 2, 2, 2, 2, 2, vct);
 
    addscale(-4*M_PI, tempC, rhoc, nxc, nyc, nzc); 
    scale(tempC, d, nxc, nyc, nzc); 
    
    if (Cylindrical) grid->gradC2N_cyl(temp2X, temp2Y, temp2Z, tempC);
    else grid->gradC2N(temp2X, temp2Y, temp2Z, tempC);
    addscale(dt, tempX, temp2X, nxn, nyn, nzn);
    addscale(dt, tempY, temp2Y, nxn, nyn, nzn);
    addscale(dt, tempZ, temp2Z, nxn, nyn, nzn);
  }
  
  if (Cylindrical == 1)  fixBC_Cyl_Source(tempX, tempY, tempZ);
  else { 
    fixBC_Source (vct, col, tempX, tempY, tempZ);
    if (col->getCase() == "Dipole") {
      fixBC_PlanetSource (vct, col, grid, tempX , tempY , tempZ);
    }
  }

  // Lambda field annihilation
  // In the Lambda region simple set E = , so the source must be 0
  // Useful also to avoid sources in the lambda region that would
  // make the solution E = S/lambda where S are the sources computed here.
  //
  // The lines below assume that lambda is normalized to be 1
  // at its maximum.

  // Sets f=source to zero in the Lambda regoion
  if (damping==1) {
    //expscale(tempX, Lambda,-3.0, nxn, nyn, nzn);
    //expscale(tempY, Lambda,-3.0, nxn, nyn, nzn);
    //expscale(tempY, Lambda,-3.0, nxn, nyn, nzn);
    mask(tempX, Lambda_treshold, Lambda, nxn, nyn, nzn);
    mask(tempY, Lambda_treshold, Lambda, nxn, nyn, nzn);
    mask(tempZ, Lambda_treshold, Lambda, nxn, nyn, nzn);
  }

  // physical space -> Krylov space
  phys2solver(bkrylov, tempX, tempY, tempZ, nxn, nyn, nzn);
  #ifdef __PROFILING__
  clocks->stop(11);
  #endif
}

/*! Mapping of Maxwell image to give to solver */
void EMfields3D::MaxwellImage(double *im, double *vector, Grid * grid, VirtualTopology3D * vct, Collective *col) {
  #ifdef __PROFILING__
  clocks->start(12);
  #endif
  int dim = 3*(nxn - 2) * (nyn - 2) * (nzn - 2);
  eqValue(0.0, im, dim);
  //eqValue(0.0, im, 6 * (nxn - 2) * (nyn - 2) * (nzn - 2));
  // move from krylov space to physical space: E -> vect   B -> temp
  solver2phys(tempX, tempY, tempZ, vector, nxn, nyn, nzn);

  double weight_curlcurl = 0.5;
  if (col->getRemoveDivE() == "no") weight_curlcurl = 1.0;
  if (col->getRemoveDivE() == "ipic") weight_curlcurl = 0.0;

  #ifdef __PROFILING__
  clocks->start(13);
  #endif
  //communicateNodeBC(nxn, nyn, nzn, tempX, 2, 2, 2, 2, 2, 2, vct);
  //communicateNodeBC(nxn, nyn, nzn, tempY, 2, 2, 2, 2, 2, 2, vct);
  //communicateNodeBC(nxn, nyn, nzn, tempZ, 2, 2, 2, 2, 2, 2, vct);
  communicateNodeBC(nxn, nyn, nzn, tempX, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, tempY, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, tempZ, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  #ifdef __PROFILING__
  clocks->stop(13);
  #endif

  double cthdt = c*th*dt;
  //bool CurlCurl;

  //CurlCurl = false;

  if (col->getCurlCurl()) {
    // curl(curl(E))
    //Curl of curl computed calling twice the curl
    // The calling the curl(curl) operator defined directly with finite differeence
    // And combining the two
    //
  
    grid->curlN2C(tempXC, tempYC, tempZC, tempX, tempY, tempZ);
    communicateCenterBC(nxc, nyc, nzc, tempXC, 1, 1, 1, 1, 1, 1, vct);
    communicateCenterBC(nxc, nyc, nzc, tempYC, 1, 1, 1, 1, 1, 1, vct);
    communicateCenterBC(nxc, nyc, nzc, tempZC, 1, 1, 1, 1, 1, 1, vct);
    // Apply Lambda Damping to curl(E)
  
    if (damping == 1) {
      addprod(tempXC,-1.0, LambdaC, nxc, nyc, nzc);
      addprod(tempYC,-1.0, LambdaC, nxc, nyc, nzc);
      addprod(tempZC,-1.0, LambdaC, nxc, nyc, nzc);
    }
  
    grid->curlC2N(imageX, imageY, imageZ, tempXC, tempYC, tempZC);
  
    /*
    scale(imageX, 0.5,  nxn, nyn, nzn);
    scale(imageY, 0.5,  nxn, nyn, nzn);
    scale(imageZ, 0.5,  nxn, nyn, nzn);
  
    grid->curlcurlN2N(temp2X, temp2Y, temp2Z, tempX, tempY, tempZ);
    addscale(0.5, imageX, temp2X, nxn, nyn, nzn);
    addscale(0.5, imageY, temp2Y, nxn, nyn, nzn);
    addscale(0.5, imageZ, temp2Z, nxn, nyn, nzn);
    */
  
    // Calling directly the curl(curl) operator defined by finite differences
    // Works only in 2D
    //grid->curlcurlN2N(imageX, imageY, imageZ, tempX, tempY, tempZ);
  
  
    // This control is missing!!!
    //if (Cylindrical == 1) {

  }
  else {
    // curl(curl(E) = - lap(E) + grad(div(E))
    if (Cylindrical) {
      grid->lapN2N_cyl(imageX, imageY, imageZ, tempX, tempY, tempZ, vct);
    }
    else {
      if (col->getScheme()== "graddiv" || scheme == "direct") {
        grid->lapN2N_direct(imageX, tempX, vct);
        grid->lapN2N_direct(imageY, tempY, vct);
        grid->lapN2N_direct(imageZ, tempZ, vct);
      }
      else{
        grid->lapN2N(imageX, tempX, vct);
        grid->lapN2N(imageY, tempY, vct);
        grid->lapN2N(imageZ, tempZ, vct);
      }
    }

    /*
    // Laplacian computed as div(grad)
    grid->gradN2C(tempXC, tempYC, tempZC,tempX);
    communicateCenterBC(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
    communicateCenterBC(nxc, nyc, nzc, tempYC, 2, 2, 2, 2, 2, 2, vct);
    communicateCenterBC(nxc, nyc, nzc, tempZC, 2, 2, 2, 2, 2, 2, vct);
    grid->divC2N(imageX,tempXC, tempYC, tempZC);
  
    grid->gradN2C(tempXC, tempYC, tempZC,tempY);
    communicateCenterBC(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
    communicateCenterBC(nxc, nyc, nzc, tempYC, 2, 2, 2, 2, 2, 2, vct);
    communicateCenterBC(nxc, nyc, nzc, tempZC, 2, 2, 2, 2, 2, 2, vct);
    grid->divC2N(imageY,tempXC, tempYC, tempZC);
  
    grid->gradN2C(tempXC, tempYC, tempZC,tempZ);
    communicateCenterBC(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
    communicateCenterBC(nxc, nyc, nzc, tempYC, 2, 2, 2, 2, 2, 2, vct);
    communicateCenterBC(nxc, nyc, nzc, tempZC, 2, 2, 2, 2, 2, 2, vct);
    grid->divC2N(imageZ,tempXC, tempYC, tempZC);
    */
  
    // computes minus the laplacian
    scale(imageX, -1,  nxn, nyn, nzn);
    scale(imageY, -1,  nxn, nyn, nzn);
    scale(imageZ, -1,  nxn, nyn, nzn);
  
    // computes gradient of divergence in two steps
  
    if (col->getRemoveDivE() == "no" || col->getRemoveDivE() == "ipic" ) {
      if (Cylindrical) {
        grid->divN2C_cyl(tempC, tempX, tempY, tempZ);
        communicateCenterBC(nxc, nyc, nzc, tempC, 1, 1, 1, 1, 1, 1, vct);
        grid->gradC2N_cyl(temp2X, temp2Y, temp2Z, tempC);
      }
      else{
        if (col->getScheme()== "graddiv") {
          grid->graddivN2N_direct(temp2X, temp2Y, temp2Z, tempX, tempY, tempZ, vct);
        }
        else{
          grid->divN2C(tempC, tempX, tempY, tempZ);
          communicateCenterBC(nxc, nyc, nzc, tempC, 1, 1, 1, 1, 1, 1, vct);
          grid->gradC2N(temp2X, temp2Y, temp2Z, tempC);
        }
      }
  
      // direct defintion of finite differences of grad(div) only in 2D cartesina
      //grid->graddivN2N(temp2X, temp2Y, temp2Z,tempX, tempY, tempZ);
  
      // add grad(div) with laplacian
      addscale(weight_curlcurl, imageX, temp2X, nxn, nyn, nzn);
      addscale(weight_curlcurl, imageY, temp2Y, nxn, nyn, nzn);
      addscale(weight_curlcurl, imageZ, temp2Z, nxn, nyn, nzn);
    }

  } // Close logic for curl curl computed as grad(div) - del2

  // multiply by factor
  scale(imageX, cthdt*cthdt,  nxn, nyn, nzn);
  scale(imageY, cthdt*cthdt,  nxn, nyn, nzn);
  scale(imageZ, cthdt*cthdt,  nxn, nyn, nzn);

  addscale(1, imageX, tempX, nxn, nyn, nzn);
  addscale(1, imageY, tempY, nxn, nyn, nzn);
  addscale(1, imageZ, tempZ, nxn, nyn, nzn);

  //Energy Conserving Smoothing
  if (col->getEnergyConservingSmoothing()) {
    applySmoothing(tempX,tempY,tempZ, nxn, nyn, nzn, vct, col);
  }
  
  double fac = dt*th*FourPI;

  if (col->getExactMM() ) {
   // if (vct->getCartesian_rank() == 0)
   //     cout << "*** M.E from exact mass matrix ***" << endl;
    //if (vct->getCartesian_rank() == 0)
    //    cout << "*** Exact MM ***" << endl;
  for (int i=1; i<nxn-1; i++) 
    for (int j=1; j<nyn-1; j++) 
      for (int k=1; k<nzn-1; k++) {
        double MEx, MEy, MEz;
        productMassE(&MEx, &MEy, &MEz, tempX, tempY, tempZ, i, j, k);
        temp2X[i][j][k] = fac*MEx;
        temp2Y[i][j][k] = fac*MEy;
        temp2Z[i][j][k] = fac*MEz;
      }

  //Energy conserving smoothing
  communicateNodeBC(nxn, nyn, nzn, temp2X, 2, 2, 2, 2, 2, 2, vct);
  communicateNodeBC(nxn, nyn, nzn, temp2Y, 2, 2, 2, 2, 2, 2, vct);
  communicateNodeBC(nxn, nyn, nzn, temp2Z, 2, 2, 2, 2, 2, 2, vct);

  applySmoothing(temp2X,temp2Y,temp2Z, nxn, nyn, nzn, vct, col);

  for (int i=1; i<nxn-1; i++)
    for (int j=1; j<nyn-1; j++)
      for (int k=1; k<nzn-1; k++) {
        double invV = grid->getInvVOLn(i, j, k);
        temp2X[i][j][k] *= invV;
        temp2Y[i][j][k] *= invV;
        temp2Z[i][j][k] *= invV;
      }


    addscale(1.0, imageX, temp2X, nxn, nyn, nzn);
    addscale(1.0, imageY, temp2Y, nxn, nyn, nzn);
    addscale(1.0, imageZ, temp2Z, nxn, nyn, nzn);

    if (col->getRemoveDivE() == "ipic") {
      if (Cylindrical) {
        grid->divN2C_cyl(tempC, temp2X, temp2Y, temp2Z);
        communicateCenterBC(nxc, nyc, nzc, tempC, 1, 1, 1, 1, 1, 1, vct);
        grid->gradC2N_cyl(temp2X, temp2Y, temp2Z, tempC);
      }
      else {
        grid->divN2C(tempC, temp2X, temp2Y, temp2Z);
        communicateCenterBC(nxc, nyc, nzc, tempC, 1, 1, 1, 1, 1, 1, vct);
        grid->gradC2N(temp2X, temp2Y, temp2Z, tempC);
      }
  
      // add dt*th*FourPI*grad(div(M*E))
      double factor = -cthdt*cthdt*(1.0 - weight_curlcurl);
      addscale(factor, imageX, temp2X, nxn, nyn, nzn);
      addscale(factor, imageY, temp2Y, nxn, nyn, nzn);
      addscale(factor, imageZ, temp2Z, nxn, nyn, nzn);
    }

  }
  else {
    // if (vct->getCartesian_rank() == 0)
    //         cout << "*** M.E from approximate mass matrix ***" << endl;
    //
    // Add mass matrix applied to E but using the poor man approximation
    //
    //  if (vct->getCartesian_rank() == 0)
    //         cout << "*** Approximated MM ***" << endl;
    MUdot_mm(temp3X, temp3Y, temp3Z, temp2X, temp2Y, temp2Z, tempX, tempY, tempZ, grid);
    addscale(1.0, imageX, temp3X, nxn, nyn, nzn);
    addscale(1.0, imageY, temp3Y, nxn, nyn, nzn);
    addscale(1.0, imageZ, temp3Z, nxn, nyn, nzn);
  }

  if (Cylindrical == 1)  fixBC_Cyl_Image(vct, imageX, imageY, imageZ, tempX, tempY, tempZ);
  else { 
    fixBC_Image(vct, imageX, imageY, imageZ, tempX, tempY, tempZ);
    if (col->getCase() == "Dipole") {
      fixBC_PlanetImage (vct, col, grid, imageX, imageY, imageZ, tempX, tempY, tempZ);
    }
  }


  //if (col->getCase() == "GEM" || col->getCase() == "Discontinuity" || col->getCase() == "ForceFree" || col->getCase() == "MHDUCLA" ) {
  if (col->getCase() == "Discontinuity") { // || col->getCase() == "MHDUCLA" ) {
  // do nothing
  }
/*
  // Lambda Temporal damping
  else if (damping == 1 ) {
    //expmix(imageX, tempX, Lambda,-3.0, nxn, nyn, nzn);
    //expmix(imageY, tempY, Lambda,-3.0, nxn, nyn, nzn);
    //expmix(imageZ, tempZ, Lambda,-3.0, nxn, nyn, nzn);
    sumscalprod(imageX, 4 * dt , tempX, Lambda, nxn, nyn, nzn);
    sumscalprod(imageY, 4 * dt , tempY, Lambda, nxn, nyn, nzn);
    sumscalprod(imageZ, 4 * dt , tempZ, Lambda, nxn, nyn, nzn);
  }
*/
  // LAmbda Field Annihilation
  //In the Lambda region simple set E = , so the source must be 0

  else if (damping == 1) {
        eqmask(imageX, tempX, Lambda_treshold, Lambda, nxn, nyn, nzn);
        eqmask(imageY, tempY, Lambda_treshold, Lambda, nxn, nyn, nzn);
        eqmask(imageZ, tempZ, Lambda_treshold, Lambda, nxn, nyn, nzn);
      }

  // move from physical space to krylov space
  phys2solver(im, imageX, imageY, imageZ, nxn, nyn, nzn);

  #ifdef __PROFILING__
  clocks->stop(12);
  #endif
}

void EMfields3D::calculateB(Grid * grid, VirtualTopology3D * vct, Collective *col) {

  if (vct->getCartesian_rank() == 0)
    cout << "*** B CALCULATION ***" << endl;

  // calculate the curl of Eth
  if (Cylindrical) 
    grid->curlN2C_cyl(tempXC, tempYC, tempZC, Exth, Eyth, Ezth);
  else
    grid->curlN2C(tempXC, tempYC, tempZC, Exth, Eyth, Ezth);
  // calculate the curl of E_ext

  if (col->getAddExternalCurlE()) {
    if (Cylindrical)
      grid->curlN2C_cyl(tempXC2, tempYC2, tempZC2, Ex_ext, Ey_ext, Ez_ext);
    else
      grid->curlN2C(tempXC2, tempYC2, tempZC2, Ex_ext, Ey_ext, Ez_ext);
  }
//  cout<<"calling smoothing"<<endl;
  // Smoother that conserves energy
      applySmoothing(Exth,Eyth,Ezth, nxn, nyn, nzn, vct, col);
      communicateNodeBC(nxn, nyn, nzn, Exth, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
      communicateNodeBC(nxn, nyn, nzn, Eyth, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
      communicateNodeBC(nxn, nyn, nzn, Ezth, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);
 //     cout<<"called smoothing"<<endl;
  //
  // update the magnetic field
  //addscale(-c * th * dt, 1, Bxc, tempXC, nxc, nyc, nzc);
  //addscale(-c * th * dt, 1, Byc, tempYC, nxc, nyc, nzc);
  //addscale(-c * th * dt, 1, Bzc, tempZC, nxc, nyc, nzc);

  bool fare;
  fare = col->getCurlCurl();
  fare = false;
  //Set to false becuase it is best used in both formulation as on the second
  // To avoid B initla to be eliminated when we want to eliminate only the
  // waves going to the Lambda region
//  cout<<"calling addscale"<<endl;
  if (fare && damping==1) {
    // suitable to first order formulation
    addscale(-c * dt, 1, -c, Bxc, tempXC, LambdaC, nxc, nyc, nzc);
    addscale(-c * dt, 1, -c, Byc, tempYC, LambdaC, nxc, nyc, nzc);
    addscale(-c * dt, 1, -c, Bzc, tempZC, LambdaC, nxc, nyc, nzc);
  }
  else{
    // suitable to second order formulation
    addscale(-c * dt, 1, Bxc, tempXC, nxc, nyc, nzc);
    addscale(-c * dt, 1, Byc, tempYC, nxc, nyc, nzc);
    addscale(-c * dt, 1, Bzc, tempZC, nxc, nyc, nzc);
    if (col->getAddExternalCurlE()) {
      addscale(-c * dt, 1, Bxc, tempXC2, nxc, nyc, nzc);
      addscale(-c * dt, 1, Byc, tempYC2, nxc, nyc, nzc);
      addscale(-c * dt, 1, Bzc, tempZC2, nxc, nyc, nzc);
    }
  }
 // cout<<"calling communication"<<endl;
  //
  // communicate ghost
  communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

  //cout<<"calling fix B  nxc = "<< nxc << "   nyc= "<< nyc <<"   nyc= "<< nzc <<endl;
  // Boundary conditions for magnetic field
  if (Cylindrical == 1) fixBC_Cyl_B(vct);
  fixBC_B(vct, col);
 // cout<<"called fixBC_B"<<endl;

}

/*! Calculate sorgent for Poisson solver */
void EMfields3D::PoissonSource(double *bkrylov, Grid * grid, VirtualTopology3D * vct, Collective *col) {

  // OLD VERSION
  //grid->interpN2C(tempC, rhon_average);

  eqValue(0.0, tempC, nxc, nyc, nzc);
  grid->interpN2C(tempC, rhon_inj);
  scale(tempC,-4*M_PI ,nxc, nyc, nzc);

  // OLD VERSION
  //addscale(1, tempC, divE_average, nxc, nyc, nzc); 

  if (col->getCase() == "MHDUCLA" || col->getCase() == "GEM" || col->getCase() == "Discontinuity" || col->getCase() == "ForceFree")
    sumscalprod(tempC, -1, LambdaC, tempC, nxc, nyc, nzc);

  phys2solver(bkrylov, tempC, nxc, nyc, nzc);
}


/*! Mapping of Poisson image to give to solver */
void EMfields3D::PoissonImage(double *im, double *vector, Grid * grid, VirtualTopology3D * vct, Collective *col) {

  int dim = (nxc - 2) * (nyc - 2) * (nzc - 2);
  eqValue(0.0, im, dim);
  eqValue(0.0, tempXC, nxc, nyc, nzc);  // If the system is non-periodic: V(ghost) = 0
  eqValue(0.0, tempC, nxc, nyc, nzc);  // If the system is non-periodic: V(ghost) = 0
  // move from krylov space to physical space: E -> vect   B -> temp
  solver2phys(tempC, vector, nxc, nyc, nzc);

  communicateCenterBC(nxc, nyc, nzc, tempC, 1, 1, 1, 1, 1, 1, vct);

  if (Cylindrical) grid->lapC2C_cyl(tempXC, tempC, vct);
  else             grid->lapC2C(tempXC, tempC, vct);

  // Boundary conditions: phi = 0 outside of the domain
  // X
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
    for(int j=0; j<nyc; j++)
      for(int k=0; k<nzc; k++)  {
        if (Cylindrical) tempXC[0][j][k] = tempXC[1][j][k];
        else tempXC[0][j][k] = 0;
      }
  }
  if (vct->getXright_neighbor() == MPI_PROC_NULL) {
    for(int j=0; j<nyc; j++)
      for(int k=0; k<nzc; k++) 
        tempXC[nxc-1][j][k] = 0;
  }
  // Y
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxc; i++)
      for(int k=0; k<nzc; k++) 
        tempXC[i][0][k]     = 0;
  }
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxc; i++)
      for(int k=0; k<nzc; k++) 
        tempXC[i][nyc-1][k] = 0;
  }
  // Z
  if (vct->getZleft_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxc; i++)
      for(int j=0; j<nyc; j++)
        tempXC[i][j][0]     = 0;
  }
  if (vct->getZright_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxc; i++)
      for(int j=0; j<nyc; j++)
        tempXC[i][j][nzc-1] = 0;
  }

  // move from physical space to krylov space
  phys2solver(im, tempXC, nxc, nyc, nzc);

  #ifdef __PROFILING__
  clocks->stop(12);
  #endif
}

void EMfields3D::electrostaticField(VirtualTopology3D * vct, Collective *col, Grid* grid)
{
  #ifdef __PROFILING__
  clocks->start(14);
  #endif

  if (Cylindrical) grid->gradC2N_cyl(Exth, Eyth, Ezth, Phic);
  else             grid->gradC2N(Exth, Eyth, Ezth, Phic);
  scale(Exth,-1, nxn, nyn, nzn);
  scale(Eyth,-1, nxn, nyn, nzn);
  scale(Ezth,-1, nxn, nyn, nzn);

  BC_E_Poisson(vct,  Exth, Eyth, Ezth);

  eqValue(0.0,  Bxc, nxc, nyc, nzc);
  eqValue(0.0,  Byc, nxc, nyc, nzc);
  eqValue(0.0,  Bzc, nxc, nyc, nzc);

  eq( Ex, Exth, nxn, nyn, nzn);
  eq( Ey, Eyth, nxn, nyn, nzn);
  eq( Ez, Ezth, nxn, nyn, nzn);

  // communicate so the interpolation can have good values
  communicateNodeBC(nxn, nyn, nzn, Exth, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Eyth, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ezth, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ex,   col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ey,   col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ez,   col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  #ifdef __PROFILING__
  clocks->stop(14);
  #endif
}

// Calculate the product of the mass matrix with the vector v
void EMfields3D::productMassE(double* MEx, double* MEy, double* MEz, double ***vX, double ***vY, double ***vZ, int i, int j, int k)
{
  double resX = 0;
  double resY = 0;
  double resZ = 0;

  // First the nodes that have been computed in the node i,j,k
  for (int g=0; g<NE_MASS; g++) {
    int i1 = i + NeNo.getX(g);
    int j1 = j + NeNo.getY(g);
    int k1 = k + NeNo.getZ(g);

    resX += vX[i1][j1][k1]*Mxx[g][i][j][k] 
          + vY[i1][j1][k1]*Myx[g][i][j][k] 
          + vZ[i1][j1][k1]*Mzx[g][i][j][k];
                              
    resY += vX[i1][j1][k1]*Mxy[g][i][j][k] 
          + vY[i1][j1][k1]*Myy[g][i][j][k] 
          + vZ[i1][j1][k1]*Mzy[g][i][j][k];
                              
    resZ += vX[i1][j1][k1]*Mxz[g][i][j][k] 
          + vY[i1][j1][k1]*Myz[g][i][j][k] 
          + vZ[i1][j1][k1]*Mzz[g][i][j][k];

    if (g == 0) continue;
    int i2 = i - NeNo.getX(g);
    int j2 = j - NeNo.getY(g);
    int k2 = k - NeNo.getZ(g);
    resX += vX[i2][j2][k2]*Mxx[g][i2][j2][k2] 
          + vY[i2][j2][k2]*Myx[g][i2][j2][k2] 
          + vZ[i2][j2][k2]*Mzx[g][i2][j2][k2];
                              
    resY += vX[i2][j2][k2]*Mxy[g][i2][j2][k2] 
          + vY[i2][j2][k2]*Myy[g][i2][j2][k2] 
          + vZ[i2][j2][k2]*Mzy[g][i2][j2][k2];
                              
    resZ += vX[i2][j2][k2]*Mxz[g][i2][j2][k2] 
          + vY[i2][j2][k2]*Myz[g][i2][j2][k2] 
          + vZ[i2][j2][k2]*Mzz[g][i2][j2][k2];


  }

  *MEx = resX;
  *MEy = resY;
  *MEz = resZ;
}

double EMfields3D::productMassEV(double ***vX, int i, int j, int k, Grid* grid)
{
  double res = 0;

  // First the nodes that have been computed in the node i,j,k
  for (int g=0; g<NE_MASS; g++) {
    int i1 = i + NeNo.getX(g);
    int j1 = j + NeNo.getY(g);
    int k1 = k + NeNo.getZ(g);

    double V1 = 1.0/grid->getInvVOLn(i1,j1,k1);
    res += V1*vX[i1][j1][k1]*Mxx[g][i][j][k];
                              
    if (g == 0) continue;
    int i2 = i - NeNo.getX(g);
    int j2 = j - NeNo.getY(g);
    int k2 = k - NeNo.getZ(g);
    double V2 = 1.0/grid->getInvVOLn(i2,j2,k2);
    res += V2*vX[i2][j2][k2]*Mxx[g][i2][j2][k2];

  }
  return res;
}


/*! interpolate charge density and pressure density from node to center */
void EMfields3D::interpDensitiesN2C(VirtualTopology3D * vct, Grid * grid) {
  // do we need communication or not really?
  for (int is=0; is<ns; is++) grid->interpN2C(rhocs[is], rhons[is]);
}

/*! communicate ghost for grid -> Particles interpolation */
void EMfields3D::communicateGhostP2G(VirtualTopology3D * vct) {

  int rank = vct->getCartesian_rank();

  // interpolate adding common nodes among processors
  communicateInterp(nxn, nyn, nzn, Jxh, 0, 0, 0, 0, 0, 0, vct);
  communicateInterp(nxn, nyn, nzn, Jyh, 0, 0, 0, 0, 0, 0, vct);
  communicateInterp(nxn, nyn, nzn, Jzh, 0, 0, 0, 0, 0, 0, vct);
  for (int i=0; i<ns; i++) {
    communicateInterp(nxn, nyn, nzn, i, Jxhs, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Jyhs, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Jzhs, 0, 0, 0, 0, 0, 0, vct);
    #ifndef _CHARGE_FROM_CURRENT_
    communicateInterp(nxn, nyn, nzn, i, rhons, 0, 0, 0, 0, 0, 0, vct);
    #else
    if (i == 1) communicateInterp(nxn, nyn, nzn, i, rhons, 0, 0, 0, 0, 0, 0, vct);
    #endif
  }
  for (int i=0; i<NE_MASS; i++) { 
    communicateInterp(nxn, nyn, nzn, i, Mxx, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Mxy, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Mxz, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Myx, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Myy, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Myz, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Mzx, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Mzy, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Mzz, 0, 0, 0, 0, 0, 0, vct);
  }

  // put the correct values on ghost cells
  communicateNode_P(nxn, nyn, nzn, Jxh, vct);
  communicateNode_P(nxn, nyn, nzn, Jyh, vct);
  communicateNode_P(nxn, nyn, nzn, Jzh, vct);
  for (int i=0; i<ns; i++) {
    communicateNode_P(nxn, nyn, nzn, Jxhs, i, vct);
    communicateNode_P(nxn, nyn, nzn, Jyhs, i, vct);
    communicateNode_P(nxn, nyn, nzn, Jzhs, i, vct);
    #ifndef _CHARGE_FROM_CURRENT_
    communicateNode_P(nxn, nyn, nzn, rhons, i, vct);
    #else
    if (i == 1) communicateNode_P(nxn, nyn, nzn, rhons, i, vct);
    #endif
  }
  for (int i=0; i<NE_MASS; i++) {
    communicateNode_P(nxn, nyn, nzn, Mxx, i, vct);
    communicateNode_P(nxn, nyn, nzn, Mxy, i, vct);
    communicateNode_P(nxn, nyn, nzn, Mxz, i, vct);
    communicateNode_P(nxn, nyn, nzn, Myx, i, vct);
    communicateNode_P(nxn, nyn, nzn, Myy, i, vct);
    communicateNode_P(nxn, nyn, nzn, Myz, i, vct);
    communicateNode_P(nxn, nyn, nzn, Mzx, i, vct);
    communicateNode_P(nxn, nyn, nzn, Mzy, i, vct);
    communicateNode_P(nxn, nyn, nzn, Mzz, i, vct);
  }



  // If in cylindrical coordinates, set to zero the mass matrices of the ghost node
  // at the left of the axis
  if (Cylindrical == 1 && xStart == 0) {
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++) 
        for (int g=0; g<NE_MASS; g++) {
          Mxx[g][0][j][k] = 0;
          Mxy[g][0][j][k] = 0;
          Mxz[g][0][j][k] = 0;
          Myx[g][0][j][k] = 0;
          Myy[g][0][j][k] = 0;
          Myz[g][0][j][k] = 0;
          Mzx[g][0][j][k] = 0;
          Mzy[g][0][j][k] = 0;
          Mzz[g][0][j][k] = 0;
        }
  }
  
//  if (xStart == 0.0) {
//    for (int j = 0; j < nyn; j++)
//      for (int k = 0; k < nzn; k++) 
//        for (int g=0; g<NE_MASS; g++) {
//          Mxx[g][0][j][k] = 2.0*Mxx[g][0][j][k]; 
//          Mxy[g][0][j][k] = 2.0*Mxy[g][0][j][k];
//          Mxz[g][0][j][k] = 2.0*Mxz[g][0][j][k];
//          Myx[g][0][j][k] = 2.0*Myx[g][0][j][k];
//          Myy[g][0][j][k] = 2.0*Myy[g][0][j][k];
//          Myz[g][0][j][k] = 2.0*Myz[g][0][j][k];
//          Mzx[g][0][j][k] = 2.0*Mzx[g][0][j][k];
//          Mzy[g][0][j][k] = 2.0*Mzy[g][0][j][k];
//          Mzz[g][0][j][k] = 2.0*Mzz[g][0][j][k];
//        }
//  }
//  if (xEnd == Lx) {
//    for (int j = 0; j < nyn; j++)
//      for (int k = 0; k < nzn; k++) 
//        for (int g=0; g<NE_MASS; g++) {
//          Mxx[g][nxn-1][j][k] = 2.0*Mxx[g][nxn-1][j][k];
//          Mxy[g][nxn-1][j][k] = 2.0*Mxy[g][nxn-1][j][k];
//          Mxz[g][nxn-1][j][k] = 2.0*Mxz[g][nxn-1][j][k];
//          Myx[g][nxn-1][j][k] = 2.0*Myx[g][nxn-1][j][k];
//          Myy[g][nxn-1][j][k] = 2.0*Myy[g][nxn-1][j][k];
//          Myz[g][nxn-1][j][k] = 2.0*Myz[g][nxn-1][j][k];
//          Mzx[g][nxn-1][j][k] = 2.0*Mzx[g][nxn-1][j][k];
//          Mzy[g][nxn-1][j][k] = 2.0*Mzy[g][nxn-1][j][k];
//          Mzz[g][nxn-1][j][k] = 2.0*Mzz[g][nxn-1][j][k];
//        }
//  }

}

/*! communicate ghost for grid -> Particles interpolation: Only curernt and density*/
void EMfields3D::communicateGhostP2G_JP(VirtualTopology3D * vct) {

  int rank = vct->getCartesian_rank();

  // interpolate adding common nodes among processors
  for (int i=0; i<ns; i++) { 
    communicateInterp(nxn, nyn, nzn, i, Jxs, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Jys, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, Jzs, 0, 0, 0, 0, 0, 0, vct);

    communicateInterp(nxn, nyn, nzn, i, EFxs, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, EFys, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, EFzs, 0, 0, 0, 0, 0, 0, vct);

    if (SaveHeatFluxTensor) {
      communicateInterp(nxn, nyn, nzn, i, Qxxxs, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qxxys, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qxyys, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qxzzs, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qyyys, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qyzzs, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qzzzs, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qxyzs, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qxxzs, 0, 0, 0, 0, 0, 0, vct);
      communicateInterp(nxn, nyn, nzn, i, Qyyzs, 0, 0, 0, 0, 0, 0, vct);
    }

    communicateInterp(nxn, nyn, nzn, i, pXXsn, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, pXYsn, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, pXZsn, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, pYYsn, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, pYZsn, 0, 0, 0, 0, 0, 0, vct);
    communicateInterp(nxn, nyn, nzn, i, pZZsn, 0, 0, 0, 0, 0, 0, vct);
  }

  // put the correct values on ghost cells
  for (int i=0; i<ns; i++) { 
    communicateNode_P(nxn, nyn, nzn, Jxs, i, vct);
    communicateNode_P(nxn, nyn, nzn, Jys, i, vct);
    communicateNode_P(nxn, nyn, nzn, Jzs, i, vct);

    communicateNode_P(nxn, nyn, nzn, EFxs, i, vct);
    communicateNode_P(nxn, nyn, nzn, EFys, i, vct);
    communicateNode_P(nxn, nyn, nzn, EFzs, i, vct);

    if (SaveHeatFluxTensor) {
      communicateNode_P(nxn, nyn, nzn, Qxxxs, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qxxys, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qxyys, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qxzzs, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qyyys, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qyzzs, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qzzzs, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qxyzs, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qxxzs, i, vct);
      communicateNode_P(nxn, nyn, nzn, Qyyzs, i, vct);
    }

    communicateNode_P(nxn, nyn, nzn, pXXsn, i, vct);
    communicateNode_P(nxn, nyn, nzn, pXYsn, i, vct);
    communicateNode_P(nxn, nyn, nzn, pXZsn, i, vct);
    communicateNode_P(nxn, nyn, nzn, pYYsn, i, vct);
    communicateNode_P(nxn, nyn, nzn, pYZsn, i, vct);
    communicateNode_P(nxn, nyn, nzn, pZZsn, i, vct);
  }
}


/*! communicate ghost for grid -> Particles interpolation: Only curernt and density*/
void EMfields3D::communicateGhostP2G_Rho(VirtualTopology3D * vct) {

  int rank = vct->getCartesian_rank();

  // interpolate adding common nodes among processors
  for (int i=0; i<ns; i++) { 
    communicateInterp(nxn, nyn, nzn, i, rhons, 2, 2, 2, 2, 2, 2, vct);
    communicateInterp(nxn, nyn, nzn, i, Nns, 2, 2, 2, 2, 2, 2, vct);
  }

  // put the correct values on ghost cells
  for (int i=0; i<ns; i++) { 
    communicateNode_P(nxn, nyn, nzn, rhons, i, vct);
    communicateNode_P(nxn, nyn, nzn, Nns, i, vct);
  }
}


/* Interpolate the magnetic fields from centers to nodes */
void EMfields3D::centers2nodesB(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (Cylindrical == 1) fixGhostB();

  if (col->getCase() == "GEM" || col->getCase() == "GEMNoVelShear")
    fixBgem(grid,vct);
  else if ( col->getCase() == "Discontinuity" )
    fixBdiscontinuity(grid,vct);

  grid->interpC2N(Bxn,Bxc);
  grid->interpC2N(Byn,Byc);
  grid->interpC2N(Bzn,Bzc);
  communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

/*
for (int j = 0; j < nyn; j++)
for (int k = 0; k < nzn; k++) {
printf("%d %d %13.6e %13.6e %13.6e\n",j,k,Bxn[1][j][k], Byn[1][j][k], Bzn[1][j][k]);
}
getchar();
*/

}


/*! add an amount of charge at cell X,Y,Z */
void EMfields3D::addQrem(double val, int X, int Y, int Z, int is) {
  Qrem[is][X][Y][Z] += val;
}

/*! add an amount of charge density to charge density field at node X,Y */
void EMfields3D::addRho(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        rhons[is][X - i][Y - j][Z - k] += temp * invVOLn[X - i][Y - j][Z - k];
      }
}

/*! add an amount of number of particles at node X,Y */
void EMfields3D::addN(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        Nns[is][X - i][Y - j][Z - k] += temp;
      }
}

/** add an amount of current density to current density - direction X to current density field on the node*/
void EMfields3D::addJxh(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        Jxhs[is][X - i][Y - j][Z - k] += temp;
      }
}
/** add an amount of current density - direction Y to current density field on the node */
void EMfields3D::addJyh(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        Jyhs[is][X - i][Y - j][Z - k] += temp;
      }
}
/** add an amount of current density - direction Z to current density field on the node */
void EMfields3D::addJzh(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        Jzhs[is][X - i][Y - j][Z - k] += temp;
      }
}

/** add an amount of current density to current density - direction X to current density field on the node*/
void EMfields3D::addJx(double weight[][2][2], int X, int Y, int Z, int ns) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        Jxs[ns][X - i][Y - j][Z - k] += temp*invVOLn[X - i][Y - j][Z - k];
      }
}
/** add an amount of current density - direction Y to current density field on the node */
void EMfields3D::addJy(double weight[][2][2], int X, int Y, int Z, int ns) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        Jys[ns][X - i][Y - j][Z - k] += temp*invVOLn[X - i][Y - j][Z - k];
      }
}
/** add an amount of current density - direction Z to current density field on the node */
void EMfields3D::addJz(double weight[][2][2], int X, int Y, int Z, int ns) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++) {
        const double temp = weight[i][j][k];
        Jzs[ns][X - i][Y - j][Z - k] += temp*invVOLn[X - i][Y - j][Z - k];
      }
}

/*! add an amount of charge energy to EF density - direction X to EF density field on the node */
void EMfields3D::addEFx(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        EFxs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
/*! add an amount of  energy flyx to EF  - direction Y to EF density field on the node */
void EMfields3D::addEFy(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        EFys[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
/*! add an amount of energy flux to EF  - direction Z to EF density field on the node */
void EMfields3D::addEFz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        EFzs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}

/*! add an amount of charge heat flux density  - direction X to heat flux density on the node */
void EMfields3D::addQxxx(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qxxxs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQxxy(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qxxys[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQxyy(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qxyys[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQxzz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qxzzs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQyyy(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qyyys[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQyzz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qyzzs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQzzz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qzzzs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQxyz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qxyzs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQxxz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qxxzs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
void EMfields3D::addQyyz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        Qyyzs[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}

/** add an amount of current density to mass matrix field at node X,Y */
void EMfields3D::addMass(double val[3][3], int X, int Y, int Z, int ind) {
  Mxx[ind][X][Y][Z] += val[0][0];
  Mxy[ind][X][Y][Z] += val[0][1];
  Mxz[ind][X][Y][Z] += val[0][2];
  Myx[ind][X][Y][Z] += val[1][0];
  Myy[ind][X][Y][Z] += val[1][1];
  Myz[ind][X][Y][Z] += val[1][2];
  Mzx[ind][X][Y][Z] += val[2][0];
  Mzy[ind][X][Y][Z] += val[2][1];
  Mzz[ind][X][Y][Z] += val[2][2];
}
void EMfields3D::addMassXX(double val, int X, int Y, int Z, int ind) {
  Mxx[ind][X][Y][Z] += val;
}

/*! add an amount of pressure density - direction XX to current density field on the node */
void EMfields3D::addPxx(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        pXXsn[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
/*! add an amount of pressure density - direction XY to current density field on the node */
void EMfields3D::addPxy(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        pXYsn[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
/*! add an amount of pressure density - direction XZ to current density field on the node */
void EMfields3D::addPxz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        pXZsn[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
/*! add an amount of pressure density - direction YY to current density field on the node */
void EMfields3D::addPyy(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        pYYsn[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
/*! add an amount of pressure density - direction YZ to current density field on the node */
void EMfields3D::addPyz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        pYZsn[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}
/*! add an amount of pressure density - direction ZZ to current density field on the node */
void EMfields3D::addPzz(double weight[][2][2], int X, int Y, int Z, int is) {
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        pZZsn[is][X - i][Y - j][Z - k] += weight[i][j][k] * invVOLn[X - i][Y - j][Z - k];
}

void EMfields3D::setZeroRho(int i0) {
  for (int i=i0; i<ns; i++) {
    eqValue(0.0, rhons[i],  nxn, nyn, nzn);
    eqValue(0.0, rhocs[i],  nxc, nyc, nzc);
  }
  eqValue(0.0, Nns, ns,  nxn, nyn, nzn);
}

/*! set to 0 all the densities fields expect from rho*/
void EMfields3D::setZeroDensities() {
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++) {
        Jxh [i][j][k] = 0.0;
        Jyh [i][j][k] = 0.0;
        Jzh [i][j][k] = 0.0;
        rhon[i][j][k] = 0.0;
      }

  setZeroMass();

  for (int kk = 0; kk < ns; kk++)
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          //rhons[kk][i][j][k] = 0.0;
          Jxs[kk][i][j][k] = 0.0;
          Jys[kk][i][j][k] = 0.0;
          Jzs[kk][i][j][k] = 0.0;
          Jxhs[kk][i][j][k] = 0.0;
          Jyhs[kk][i][j][k] = 0.0;
          Jzhs[kk][i][j][k] = 0.0;
          EFxs  [kk][i][j][k] = 0.0;
          EFys  [kk][i][j][k] = 0.0;
          EFzs  [kk][i][j][k] = 0.0;
          if (SaveHeatFluxTensor) {
            Qxxxs [kk][i][j][k] = 0.0;
            Qxxys [kk][i][j][k] = 0.0;
            Qxyys [kk][i][j][k] = 0.0;
            Qxzzs [kk][i][j][k] = 0.0;
            Qyyys [kk][i][j][k] = 0.0;
            Qyzzs [kk][i][j][k] = 0.0;
            Qzzzs [kk][i][j][k] = 0.0;
            Qxyzs [kk][i][j][k] = 0.0;
            Qxxzs [kk][i][j][k] = 0.0;
            Qyyzs [kk][i][j][k] = 0.0;
          }
          pXXsn[kk][i][j][k] = 0.0;
          pXYsn[kk][i][j][k] = 0.0;
          pXZsn[kk][i][j][k] = 0.0;
          pYYsn[kk][i][j][k] = 0.0;
          pYZsn[kk][i][j][k] = 0.0;
          pZZsn[kk][i][j][k] = 0.0;
        }
}

void EMfields3D::setZeroMass() {
  for (int c = 0; c < NE_MASS; c++) 
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
         Mxx[c][i][j][k] = 0;
         Mxy[c][i][j][k] = 0;
         Mxz[c][i][j][k] = 0;
         Myx[c][i][j][k] = 0;
         Myy[c][i][j][k] = 0;
         Myz[c][i][j][k] = 0;
         Mzx[c][i][j][k] = 0;
         Mzy[c][i][j][k] = 0;
         Mzz[c][i][j][k] = 0;
        }
}
/*!SPECIES: Sum the charge density of different species on NODES */
void EMfields3D::sumOverSpecies(VirtualTopology3D * vct, Grid *grid) {
  for (int is = 0; is < ns; is++)
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          rhon[i][j][k] += rhons[is][i][j][k];
          Jxh[i][j][k]  += Jxhs[is][i][j][k];
          Jyh[i][j][k]  += Jyhs[is][i][j][k];
          Jzh[i][j][k]  += Jzhs[is][i][j][k];
        }
  communicateNode_P(nxn, nyn, nzn, rhon, vct);
  grid->interpN2C(rhoc, rhon);
  communicateCenterBC(nxc, nyc, nzc, rhoc, 2, 2, 2, 2, 2, 2, vct);

}

void EMfields3D::sumOverSpecies_Rho(VirtualTopology3D * vct) {

  eqValue(0.0,rhon, nxn,nyn,nzn);
  for (int is = 0; is < ns; is++)
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          rhon[i][j][k] += rhons[is][i][j][k];
        }
}


void EMfields3D::interpolateCenterSpecies(Grid* grid, VirtualTopology3D * vct) {
  grid->interpN2C(rhoc, rhon);
  communicateCenterBC(nxc, nyc, nzc, rhoc, 2, 2, 2, 2, 2, 2, vct);

  for (int is = 0; is < ns; is++) {
    grid->interpN2C(rhoc_avg_sp[is], rhons[is]);
        communicateCenterBC(nxc, nyc, nzc, rhoc_avg_sp[is], 2, 2, 2, 2, 2, 2, vct);
  }

  /*
  // Obtain electron charge density (no time averaging despite the name)
    grid->interpN2C(rhoc_avg_ele, rhons[0]);
    communicateCenterBC(nxc, nyc, nzc, rhoc_avg_ele, 2, 2, 2, 2, 2, 2, vct);
    if (ns > 2) {
      grid->interpN2C(tempC, rhons[2]);
      communicateCenterBC(nxc, nyc, nzc, tempC, 2, 2, 2, 2, 2, 2, vct);
      addscale(1.0, rhoc_avg_ele, tempC, nxc, nyc, nzc);
    }

    // Obtain ion charge density (no time averaging despite the name)
    grid->interpN2C(rhoc_avg_ion, rhons[1]);
    communicateCenterBC(nxc, nyc, nzc, rhoc_avg_ion, 2, 2, 2, 2, 2, 2, vct);
    if (ns > 3) {
      grid->interpN2C(tempC, rhons[3]);
      communicateCenterBC(nxc, nyc, nzc, tempC, 2, 2, 2, 2, 2, 2, vct);
      addscale(1.0, rhoc_avg_ion, tempC, nxc, nyc, nzc);
    }
          */


}

/*! initialize Magnetic and Electric Field with initial configuration */
void EMfields3D::init(VirtualTopology3D * vct, Grid * grid, Collective *col) {
    double urms2;
  if (B0x_ext != 0 or B0y_ext != 0 or B0z_ext != 0) Fext = 1;
  if (E0x_ext != 0 or E0y_ext != 0 or E0z_ext != 0) Fext = 1;
  if (B0x != 0 or B0y != 0 or B0z != 0) Fzro = 1;
  
  double kx = 2*M_PI/Lx;
  double ky = 2*M_PI/Ly;
  double kz = 2*M_PI/Lz;
  if (restart1 == 0) {
    for (int i = 0; i < nxn; i++) {
      for (int j = 0; j < nyn; j++) {
        for (int k = 0; k < nzn; k++) {
          for (int is = 0; is < ns; is++) {
            rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          Bxn[i][j][k] = B0x;
          Byn[i][j][k] = B0y;
          Bzn[i][j][k] = B0z;
          Bx_ext[i][j][k] = B0x_ext;
          By_ext[i][j][k] = B0y_ext;
          Bz_ext[i][j][k] = B0z_ext;
          Ex[i][j][k] = E0x;
          Ey[i][j][k] = E0y;
          Ez[i][j][k] = E0z;
          Ex_ext[i][j][k] = E0x_ext;
          Ey_ext[i][j][k] = E0y_ext;
          Ez_ext[i][j][k] = E0z_ext;
        }
      }
    }

    // initialize B on centers
    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    for (int is = 0; is < ns; is++) 
      grid->interpN2C(rhocs, is, rhons);

    eq(Ex_rs, Ex, nxn, nyn, nzn);
        eq(Ey_rs, Ey, nxn, nyn, nzn);
        eq(Ez_rs, Ez, nxn, nyn, nzn);

        eq(Bx_rs, Bxn, nxn, nyn, nzn);
        eq(By_rs, Byn, nxn, nyn, nzn);
        eq(Bz_rs, Bzn, nxn, nyn, nzn);

        eq(Bxc_rs, Bxc, nxc, nyc, nzc);
        eq(Byc_rs, Byc, nxc, nyc, nzc);
        eq(Bzc_rs, Bzc, nxc, nyc, nzc);

        eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
        eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
          eq(Jxs_rs, rhons, nxn, nyn, nzn, ns);
          eq(Jys_rs, rhons, nxn, nyn, nzn, ns);
          eq(Jzs_rs, rhons, nxn, nyn, nzn, ns);
          eq(pXXsn_rs, rhons, nxn, nyn, nzn, ns);
          eq(pYYsn_rs, rhons, nxn, nyn, nzn, ns);
          eq(pZZsn_rs, rhons, nxn, nyn, nzn, ns);
        for (int is = 0; is < ns; is++) {
          //grid->interpN2C(rhocs_rs, is, rhons_rs);
          scale(Jxs_rs, u0[is], is, nxn, nyn, nzn);
          scale(Jys_rs, v0[is], is, nxn, nyn, nzn);
          scale(Jzs_rs, w0[is], is, nxn, nyn, nzn);
          urms2 = pow(u0[is],2.0)+pow(uth[is],2.0);
          scale(pXXsn_rs, urms2, is, nxn, nyn, nzn);
          urms2 = pow(v0[is],2.0)+pow(vth[is],2.0);
          scale(pYYsn_rs, urms2, is, nxn, nyn, nzn);
          urms2 = pow(w0[is],2.0)+pow(wth[is],2.0);
          scale(pZZsn_rs, urms2, is, nxn, nyn, nzn);
        }

          //SetLambdaSmooth(vct, grid, col);

  }
  else {                        // READING FROM RESTART
    if (vct->getCartesian_rank() == 0)
      cout << "LOADING EM FIELD FROM RESTART FILE in " + RestartDirName + "/restart.hdf" << endl;
    stringstream ss;
    ss << vct->getCartesian_rank();
    string name_file = RestartDirName + "/restart" + ss.str() + ".hdf";
    // hdf stuff 
    hid_t file_id, dataspace;
    hid_t datatype, dataset_id;
    herr_t status;
    size_t size;
    hsize_t dims_out[3];        /* dataset dimensions */
    int status_n;

    // open the hdf file
    file_id = H5Fopen(name_file.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
    if (file_id < 0) {
      cout << "couldn't open file: " << name_file << endl;
      cout << "RESTART NOT POSSIBLE" << endl;
    }

    dataset_id = H5Dopen2(file_id, "/fields/Bx/cycle_0", H5P_DEFAULT); // HDF 1.8.8
    datatype = H5Dget_type(dataset_id);
    size = H5Tget_size(datatype);
    dataspace = H5Dget_space(dataset_id);
    status_n = H5Sget_simple_extent_dims(dataspace, dims_out, NULL);



    // Bxn
    double *temp_storage = new double[dims_out[0] * dims_out[1] * dims_out[2]];
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, temp_storage);
    int k = 0;
    for (int i = 1; i < nxn - 1; i++)
      for (int j = 1; j < nyn - 1; j++)
        for (int jj = 1; jj < nzn - 1; jj++)
          Bxn[i][j][jj] = temp_storage[k++];


    status = H5Dclose(dataset_id);

    // Byn
    dataset_id = H5Dopen2(file_id, "/fields/By/cycle_0", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, temp_storage);
    k = 0;
    for (int i = 1; i < nxn - 1; i++)
      for (int j = 1; j < nyn - 1; j++)
        for (int jj = 1; jj < nzn - 1; jj++)
          Byn[i][j][jj] = temp_storage[k++];

    status = H5Dclose(dataset_id);


    // Bzn
    dataset_id = H5Dopen2(file_id, "/fields/Bz/cycle_0", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, temp_storage);
    k = 0;
    for (int i = 1; i < nxn - 1; i++)
      for (int j = 1; j < nyn - 1; j++)
        for (int jj = 1; jj < nzn - 1; jj++)
          Bzn[i][j][jj] = temp_storage[k++];

    status = H5Dclose(dataset_id);


    // Ex
    dataset_id = H5Dopen2(file_id, "/fields/Ex/cycle_0", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, temp_storage);
    k = 0;
    for (int i = 1; i < nxn - 1; i++)
      for (int j = 1; j < nyn - 1; j++)
        for (int jj = 1; jj < nzn - 1; jj++)
          Ex[i][j][jj] = temp_storage[k++];

    status = H5Dclose(dataset_id);


    // Ey 
    dataset_id = H5Dopen2(file_id, "/fields/Ey/cycle_0", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, temp_storage);
    k = 0;
    for (int i = 1; i < nxn - 1; i++)
      for (int j = 1; j < nyn - 1; j++)
        for (int jj = 1; jj < nzn - 1; jj++)
          Ey[i][j][jj] = temp_storage[k++];

    status = H5Dclose(dataset_id);

    // Ez 
    dataset_id = H5Dopen2(file_id, "/fields/Ez/cycle_0", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, temp_storage);
    k = 0;
    for (int i = 1; i < nxn - 1; i++)
      for (int j = 1; j < nyn - 1; j++)
        for (int jj = 1; jj < nzn - 1; jj++)
          Ez[i][j][jj] = temp_storage[k++];

    status = H5Dclose(dataset_id);

    // open the charge density for species

    stringstream *species_name = new stringstream[ns];
    for (int is = 0; is < ns; is++) {
      species_name[is] << is;
      string name_dataset = "/moments/species_" + species_name[is].str() + "/rho/cycle_0";
      dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
      status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, temp_storage);
      k = 0;
      for (int i = 1; i < nxn - 1; i++)
        for (int j = 1; j < nyn - 1; j++)
          for (int jj = 1; jj < nzn - 1; jj++)
            rhons[is][i][j][jj] = temp_storage[k++];

      communicateNode_P(nxn, nyn, nzn, rhons, is, vct);
      status = H5Dclose(dataset_id);

    }

    if (col->getCase()=="Dipole") {
      cout << "Dipole case not implemented" << endl;
    }

    // ConstantChargeOpenBC(grid, vct);

    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // initialize B on centers
    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // communicate E
    communicateNodeBC(nxn, nyn, nzn, Ex, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Ey, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Ez, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
    // close the hdf file
    status = H5Fclose(file_id);
    delete[]temp_storage;
    delete[]species_name;
  }


  }

double LOG_COSH(double x) {
  double res;
  if (fabs(x) > 18.5) res = fabs(x) - log(2.0);
  else res = log(cosh(x));

  return res;
}

/* Double Harris sheet in relativistic equilibrium --- pair plasmas */
void EMfields3D::initDoubleHarrisRel_pairs(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  const double sigma = input_param[0];
  const double eta = input_param[1];
  const double dCS = input_param[2];
  const double perturb_amp = input_param[3];
  const double guideField_ratio = input_param[4];
  double thb = col->getUth(0);
  double rho0  = rhoINIT[0]/FourPI;
  double B0x = sqrt(sigma*4.0*M_PI*rho0*2.0);
  double rhoCS = eta*rho0;
  double w0CS = B0x/(2.0*FourPI*rhoCS*dCS/c);
  double g0CS = 1.0/sqrt(1.0-w0CS*w0CS);
  double thCS = B0x*B0x/(2.0*FourPI*2.0*rhoCS)*g0CS;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------------" << endl;
      cout << "Initialize relativistic Harris with perturbation" << endl;
      cout << "------------------------------------------------" << endl;
      cout << "Background total sigma     = " << sigma                            << endl; 
      cout << "Background total beta      = " << 2.0*rho0*thb/(B0x*B0x/2.0/FourPI) << endl;
      cout << "Background temperature     = " << thb                             << endl; 
      cout << "Density ratio in CS        = " << eta                              << endl; 
      cout << "Drifiting temperature      = " << thCS                             << endl; 
      cout << "Drift gamma                = " << g0CS                             << endl; 
      cout << "Amplitude Perturbation     = " << perturb_amp                      << endl; 
      cout << "Guide field/upstream field = " << guideField_ratio                 << endl; 
      cout << "-----------------------------------------------" << endl;
    }

    // Initial magnetic field components
    double x14=Lx/4.0;
    double x34=3.0*Lx/4.0;
    double y12=Ly/2.0;
    double y14=Ly/4.0;
    double y34=3.0*Ly/4.0;
    // 4 times the perturbation height
    double ym=Ly;
    // perturbation wavelength
    double xm=Lx;
    double xN, yN, yh, xh, cosyh, cosxh, sinyh, sinxh;
    double fBx, fBy;
    for (int i = 1; i < nxc-1; i++) {
      for (int j = 1; j < nyc-1; j++) {
        for (int k = 1; k < nzc-1; k++) {
          double xN = grid->getXC(i, j, k);
          double yN = grid->getYC(i, j, k);
          if (yN <= y12) {
            yh = yN-y14;
            xh = xN-x14;
            fBx = -1.0;
            fBy = 1.0;
          }
  	  else {
            yh = yN-y34;
            xh = xN-x34;
            fBx = 1.0;
            fBy = -1.0;
  	  }
          cosyh = cos(2.0*M_PI*yh/ym);
          cosxh = cos(2.0*M_PI*xh/xm);
          sinyh = sin(2.0*M_PI*yh/ym);
          sinxh = sin(2.0*M_PI*xh/xm);

          Bxc[i][j][k] = fBx*B0x*tanh(yh/dCS);
          // Add perturbation
          Bxc[i][j][k] = Bxc[i][j][k] * (1.0+perturb_amp*cosxh*cosyh*cosyh) 
                         + fBx*2.0*perturb_amp*cosxh*2.0*M_PI/ym*cosyh*sinyh 
                           * (B0x*dCS*LOG_COSH(y14/dCS)-B0x*dCS*LOG_COSH(yh/dCS));

          Byc[i][j][k] = fBy*2.0*perturb_amp*M_PI/xm*sinxh*cosyh*cosyh
                         * (B0x*dCS*LOG_COSH(y14/dCS)-dCS*B0x*LOG_COSH(yh/dCS));

          Bzc[i][j][k] = B0x*guideField_ratio;

          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
        }
      }
    }
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // initialize B on nodes
    grid->interpC2N(Bxn,Bxc);
    grid->interpC2N(Byn,Byc);
    grid->interpC2N(Bzn,Bzc);
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

/* Double Harris sheet in relativistic equilibrium --- ion-electron plasmas */
void EMfields3D::initDoubleHarrisRel_ionel(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  const double sigmai = input_param[0];
  const double eta = input_param[1];
  const double dCS = input_param[2]; 
  const double perturb_amp = input_param[3];
  const double guideField_ratio = input_param[4];
  double thbi = col->getUth(1);
  double thbe = col->getUth(0);
  double rho0  = rhoINIT[0]/FourPI;
  double B0x = sqrt(sigmai*4.0*M_PI*rho0);
  double rhoCS = eta*rho0;
  double w0CS = B0x/(2.0*FourPI*rhoCS*dCS/c);
  double g0CS = 1.0/sqrt(1.0-w0CS*w0CS);
  double thCSi = B0x*B0x/(2.0*FourPI*2.0*rhoCS)*g0CS;
  double thCSe = thCSi*fabs(col->getQOM(0));;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------------" << endl;
      cout << "Initialize relativistic Harris with perturbation" << endl;
      cout << "------------------------------------------------" << endl;
      cout << "Background ion sigma                = " << sigmai                             << endl;
      cout << "Background total beta               = " << 2.0*rho0*thbi/(B0x*B0x/2.0/FourPI) << endl;
      cout << "Density ratio in CS                 = " << eta                                << endl;
      cout << "Background electron temperature     = " << thbe                               << endl;
      cout << "Background electron Lorentz factor ~= " << 3.0*thbe                           << endl;
      cout << "Background ion temperature          = " << thbi                               << endl;
      cout << "Drifiting electron temperature      = " << thCSe                              << endl;
      cout << "Drifiting ion temperature           = " << thCSi                              << endl;
      cout << "Drift gamma                         = " << g0CS                               << endl;
      cout << "Amplitude Perturbation              = " << perturb_amp                        << endl;
      cout << "Guide field/upstream field          = " << guideField_ratio                   << endl;
      cout << "-----------------------------------------------" << endl;
    }

    // Initial magnetic field components
    double x14=Lx/4.0;
    double x34=3.0*Lx/4.0;
    double y12=Ly/2.0;
    double y14=Ly/4.0;
    double y34=3.0*Ly/4.0;
    // 4 times the perturbation height
    double ym=Ly;
    // perturbation wavelength
    double xm=Lx;
    double xN, yN, yh, xh, cosyh, cosxh, sinyh, sinxh;
    double fBx, fBy;
    for (int i = 0; i < nxn; i++) {
      for (int j = 0; j < nyn; j++) {
        for (int k = 0; k < nzn; k++) {
          double xN = grid->getXN(i, j, k);
          double yN = grid->getYN(i, j, k);
          if (yN <= y12) {
            yh = yN-y14;
            xh = xN-x14;
            fBx = -1.0;
            fBy = 1.0;
          }
  	  else {
            yh = yN-y34;
            xh = xN-x34;
            fBx = 1.0;
            fBy = -1.0;
  	  }
          cosyh = cos(2.0*M_PI*yh/ym);
          cosxh = cos(2.0*M_PI*xh/xm);
          sinyh = sin(2.0*M_PI*yh/ym);
          sinxh = sin(2.0*M_PI*xh/xm);

          Bxn[i][j][k] = fBx*B0x*tanh(yh/dCS);
          // Add perturbation
          Bxn[i][j][k] = Bxn[i][j][k] * (1.0+perturb_amp*cosxh*cosyh*cosyh) 
                         + fBx*2.0*perturb_amp*cosxh*2.0*M_PI/ym*cosyh*sinyh 
                           * (B0x*dCS*LOG_COSH(y14/dCS)-B0x*dCS*LOG_COSH(yh/dCS));

          Byn[i][j][k] = fBy*2.0*perturb_amp*M_PI/xm*sinxh*cosyh*cosyh
                         * (B0x*dCS*LOG_COSH(y14/dCS)-dCS*B0x*LOG_COSH(yh/dCS));

          Bzn[i][j][k] = B0x*guideField_ratio;

          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
        }
      }
    }
    // initialize B on centers
    grid->interpN2C(Bxc,Bxn);
    grid->interpN2C(Byc,Byn);
    grid->interpN2C(Bzc,Bzn);
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

/* Quasi-1D double periodic shock */
void EMfields3D::initShock1D_DoublePeriodic(VirtualTopology3D * vct, Grid * grid, Collective *col) {

  double v0  = col->getU0(1);
  double thb = col->getUth(1);

  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "-----------------------------------------------" << endl;
      cout << "Initialize quasi-1D double periodic shock      " << endl;
      cout << "-----------------------------------------------" << endl;
      cout << "Background ion sigma                = " << (B0x*B0x+B0y*B0y+B0z*B0z)/sqrt(FourPI*rhoINIT[1])    << endl;
      if (col->getRelativistic())
        cout << "Background theta_i                  = " << thb << endl;
      cout << "Background bulk velocity            = " << v0                                 << endl;
      cout << "-----------------------------------------------" << endl;
    }

    // Initial magnetic field components
    for (int i = 1; i < nxc-1; i++) 
      for (int j = 1; j < nyc-1; j++)
        for (int k = 1; k < nzc-1; k++) {
          Bxc[i][j][k] = B0x;
          Byc[i][j][k] = B0y;
          Bzc[i][j][k] = B0z;

        }
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // initialize B on nodes
    grid->interpC2N(Bxn,Bxc);
    grid->interpC2N(Byn,Byc);
    grid->interpC2N(Bzn,Bzc);
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    // Initial electric field components
    for (int i = 1; i < nxn-1; i++) 
      for (int j = 1; j < nyn-1; j++)
        for (int k = 1; k < nzn-1; k++) {
          double xN = grid->getXN(i, j, k);
          double fac = (xN>Lx/2. && xN<Lx-grid->getDX()) ? -1.0 : 1.0;
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = fac*v0*B0z;
          Ez[i][j][k] = -fac*v0*B0y;
        }
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Ex, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcBx[4],col->bcEx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Ey, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcBy[4],col->bcEy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Ez, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcBz[4],col->bcEz[5], vct);
  }
  else {
    init(vct, grid, col);  // use the fields from restart file
  }
}

/* LangevinAntenna */
void EMfields3D::initLangevinAntenna(VirtualTopology3D * vct, Grid * grid, Collective *col) {

  zeroCurrent = 1;

  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "-----------------------------------------------" << endl;
      cout << "Initialize Langevin antenna                    " << endl;
      cout << "-----------------------------------------------" << endl;
    }

    for (int i = 0; i < nxn; i++) {
      for (int j = 0; j < nyn; j++) {
        for (int k = 0; k < nzn; k++) {
          for (int is = 0; is < ns; is++) {
            rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          Bxn[i][j][k] = B0x;
          Byn[i][j][k] = B0y;
          Bzn[i][j][k] = B0z;
          Ex[i][j][k] = E0x;
          Ey[i][j][k] = E0y;
          Ez[i][j][k] = E0z;
        }
      }
    }

    // initialize B on centers
    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    for (int is = 0; is < ns; is++) 
      grid->interpN2C(rhocs, is, rhons);

  }
  else {
    init(vct, grid, col);  // use the fields from restart file
  }
}

/* Forced dynamo */
void EMfields3D::initForcedDynamo(VirtualTopology3D * vct, Grid * grid, Collective *col) {

  Fpext = true;

  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "-----------------------------------------------" << endl;
      cout << "Initialize forced dynamo                       " << endl;
      cout << "-----------------------------------------------" << endl;
    }

    for (int i = 0; i < nxn; i++) {
      for (int j = 0; j < nyn; j++) {
        for (int k = 0; k < nzn; k++) {
          for (int is = 0; is < ns; is++) {
            rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          Bxn[i][j][k] = B0x;
          Byn[i][j][k] = B0y;
          Bzn[i][j][k] = B0z;
          Ex[i][j][k] = E0x;
          Ey[i][j][k] = E0y;
          Ez[i][j][k] = E0z;
        }
      }
    }

    // initialize B on centers
    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    for (int is = 0; is < ns; is++) 
      grid->interpN2C(rhocs, is, rhons);

  }
  else {
    init(vct, grid, col);  // use the fields from restart file
  }
}

/*! initiliaze EM for GEM challange */
void EMfields3D::initGEM(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  double pertX = 0.4 * coilD;
  double pertGEM = 0.1 * coilSpacing;
  double xpert, ypert, exp_pert;
  double urms2;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize GEM Challenge with Pertubation" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is])
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * ((rhoINIT[is] / (cosh((grid->getYN(i, j, k) - Ly / 2) / delta) * cosh((grid->getYN(i, j, k) - Ly / 2) / delta)))) / FourPI;
            else
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          Bxn[i][j][k] = B1x +  B0x * tanh((grid->getYN(i, j, k) - Ly / 2) / delta);
          // add the initial GEM perturbation
          Bxn[i][j][k] += pertGEM * B0x*(M_PI/Ly)*cos(2*M_PI*grid->getXN(i,j,k)/Lx)*sin(M_PI*(grid->getYN(i,j,k)- Ly/2)/Ly );
          Byn[i][j][k] = B1y + B0y - pertGEM * B0x*(2*M_PI/Lx)*sin(2*M_PI*grid->getXN(i,j,k)/Lx)*cos(M_PI*(grid->getYN(i,j,k)- Ly/2)/Ly);
          // add the initial X perturbation
          xpert = grid->getXN(i, j, k) - Lx / 2;
          ypert = grid->getYN(i, j, k) - Ly / 2;
          exp_pert = exp(-(xpert / delta) * (xpert / delta) - (ypert / delta) * (ypert / delta));
          Bxn[i][j][k] += (B0x * pertX) * exp_pert * (-cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * ypert / delta - cos(M_PI * xpert / 10.0 / delta) * sin(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          Byn[i][j][k] += (B0x * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * xpert / delta + sin(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          // guide field
          Bzn[i][j][k] = B1z +  B0z;
        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
            for (int is = 0; is < ns; is++) {
              if (DriftSpecies[is])
                rhocs[is][i][j][k] = qom[is] / fabs(qom[is]) * ((rhoINIT[is] / (cosh((grid->getYC(i, j, k) - Ly / 2) / delta) * cosh((grid->getYN(i, j, k) - Ly / 2) / delta)))) / FourPI;
              else
                rhocs[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
            }
          // Magnetic field
          Bxc[i][j][k] = B1x + B0x * tanh((grid->getYC(i, j, k) - Ly / 2) / delta);
          // add the initial GEM perturbation
          Bxc[i][j][k] += pertGEM * B0x*(M_PI/Ly)*cos(2*M_PI*grid->getXC(i,j,k)/Lx)*sin(M_PI*(grid->getYC(i,j,k)- Ly/2)/Ly );
          Byc[i][j][k] =  B1y + B0y - pertGEM * B0x*(2*M_PI/Lx)*sin(2*M_PI*grid->getXC(i,j,k)/Lx)*cos(M_PI*(grid->getYC(i,j,k)- Ly/2)/Ly);
          // add the initial X perturbation
          xpert = grid->getXC(i, j, k) - Lx / 2;
          ypert = grid->getYC(i, j, k) - Ly / 2;
          exp_pert = exp(-(xpert / delta) * (xpert / delta) - (ypert / delta) * (ypert / delta));
          Bxc[i][j][k] += (B0x * pertX) * exp_pert * (-cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * ypert / delta - cos(M_PI * xpert / 10.0 / delta) * sin(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          Byc[i][j][k] += (B0x * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * xpert / delta + sin(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          // guide field
          Bzc[i][j][k] = B1z + B0z;

        }
 //   for (int is = 0; is < ns; is++)
 //     grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
  eq(Ex_rs, Ex, nxn, nyn, nzn);
  eq(Ey_rs, Ey, nxn, nyn, nzn);
  eq(Ez_rs, Ez, nxn, nyn, nzn);

  eq(Bx_rs, Bxn, nxn, nyn, nzn);
  eq(By_rs, Byn, nxn, nyn, nzn);
  eq(Bz_rs, Bzn, nxn, nyn, nzn);

  eq(Bxc_rs, Bxc, nxc, nyc, nzc);
  eq(Byc_rs, Byc, nxc, nyc, nzc);
  eq(Bzc_rs, Bzc, nxc, nyc, nzc);

  eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
  eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
    eq(Jxs_rs, rhons, nxn, nyn, nzn, ns);
    eq(Jys_rs, rhons, nxn, nyn, nzn, ns);
    eq(Jzs_rs, rhons, nxn, nyn, nzn, ns);
    eq(pXXsn_rs, rhons, nxn, nyn, nzn, ns);
    eq(pYYsn_rs, rhons, nxn, nyn, nzn, ns);
    eq(pZZsn_rs, rhons, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
    //grid->interpN2C(rhocs_rs, is, rhons_rs);
    scale(Jxs_rs, u0[is], is, nxn, nyn, nzn);
    scale(Jys_rs, v0[is], is, nxn, nyn, nzn);
    scale(Jzs_rs, w0[is], is, nxn, nyn, nzn);
    urms2 = pow(u0[is],2.0)+pow(uth[is],2.0);
    scale(pXXsn_rs, urms2, is, nxn, nyn, nzn);
    urms2 = pow(v0[is],2.0)+pow(vth[is],2.0);
    scale(pYYsn_rs, urms2, is, nxn, nyn, nzn);
    urms2 = pow(w0[is],2.0)+pow(wth[is],2.0);
    scale(pZZsn_rs, urms2, is, nxn, nyn, nzn);
  }

      SetLambda_Harris(grid, col);
      SetLambdaC_Harris(grid, col);
}

/*! initiliaze EM for GEM challange */
void EMfields3D::initDiscontinuity(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  double pertX = 0.4*0.;
  double pertGEM = 0.1*0.;
  double xpert, ypert, exp_pert;
  double urms2;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "--------------------------------------------------" << endl;
      cout << "Initialize Discontinuity with Possible Pertubation"  << endl;
      cout << "--------------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (jump ratio) = " << delta << endl;
      cout << "Perturbtion X-point = "<< pertX << endl;
      cout << "Perturbtion GEM-like = "<< pertGEM << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
      }
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
            if (grid->getYN(i, j, k) - Ly / 2 > 0.0) {
              rhons[is][i][j][k] = delta * qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
                Jxs_rs[is][i][j][k] = rhons[is][i][j][k] * u1[is];
                Jys_rs[is][i][j][k] = rhons[is][i][j][k] * v1[is];
                Jzs_rs[is][i][j][k] = rhons[is][i][j][k] * w1[is];
                pXXsn_rs[is][i][j][k] = rhons[is][i][j][k] * (pow(u1[is],2.0)+pow(uth1[is],2.0));
                pYYsn_rs[is][i][j][k] = rhons[is][i][j][k] * (pow(v1[is],2.0)+pow(vth1[is],2.0));
                pZZsn_rs[is][i][j][k] = rhons[is][i][j][k] * (pow(w1[is],2.0)+pow(wth1[is],2.0));
            }
            else{
                rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
                Jxs_rs[is][i][j][k] = rhons[is][i][j][k] * u0[is];
                Jys_rs[is][i][j][k] = rhons[is][i][j][k] * v0[is];
                Jzs_rs[is][i][j][k] = rhons[is][i][j][k] * w0[is];
                pXXsn_rs[is][i][j][k] = rhons[is][i][j][k] * (pow(u0[is],2.0)+pow(uth[is],2.0));
                pYYsn_rs[is][i][j][k] = rhons[is][i][j][k] * (pow(v0[is],2.0)+pow(vth[is],2.0));
                pZZsn_rs[is][i][j][k] = rhons[is][i][j][k] * (pow(w0[is],2.0)+pow(wth[is],2.0));
            }
          }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          if (grid->getYN(i, j, k) - Ly / 2 > 0.0) {
            Bxn[i][j][k] = B1x ;
              Byn[i][j][k] = B1y;
              Bzn[i][j][k] = B1z;}
          else{
            Bxn[i][j][k] = B0x;
              Byn[i][j][k] = B0y;
              Bzn[i][j][k] = B0z;}
          // add the initial GEM perturbation
          Bxn[i][j][k] += pertGEM * B0x*(M_PI/Ly)*cos(2*M_PI*grid->getXN(i,j,k)/Lx)*sin(M_PI*(grid->getYN(i,j,k)- Ly/2)/Ly );
          Byn[i][j][k] -= pertGEM * B0x*(2*M_PI/Lx)*sin(2*M_PI*grid->getXN(i,j,k)/Lx)*cos(M_PI*(grid->getYN(i,j,k)- Ly/2)/Ly);
          // add the initial X perturbation
          xpert = grid->getXN(i, j, k) - Lx / 2;
          ypert = grid->getYN(i, j, k) - Ly / 2;
          exp_pert = exp(-(xpert / delta) * (xpert / delta) - (ypert / delta) * (ypert / delta));
          Bxn[i][j][k] += (B0x * pertX) * exp_pert * (-cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * ypert / delta - cos(M_PI * xpert / 10.0 / delta) * sin(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          Byn[i][j][k] += (B0x * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * xpert / delta + sin(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          // guide field


        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
            for (int is = 0; is < ns; is++) {
                if (grid->getYC(i, j, k) - Ly / 2 > 0.0) {
                          rhocs[is][i][j][k] = delta * qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
                        }
                        else{
                            rhocs[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
                        }
            }
          // Magnetic field
            if (grid->getYC(i, j, k) - Ly / 2 > 0.0) {
                Bxc[i][j][k] = B1x ;
                Byc[i][j][k] = B1y;
                Bzc[i][j][k] = B1z;}
            else{
                  Bxc[i][j][k] = B0x;
                Byc[i][j][k] = B0y;
                Bzc[i][j][k] = B0z;}
          // add the initial GEM perturbation
          Bxc[i][j][k] += pertGEM * B0x*(M_PI/Ly)*cos(2*M_PI*grid->getXC(i,j,k)/Lx)*sin(M_PI*(grid->getYC(i,j,k)- Ly/2)/Ly );
          Byc[i][j][k] -= pertGEM * B0x*(2*M_PI/Lx)*sin(2*M_PI*grid->getXC(i,j,k)/Lx)*cos(M_PI*(grid->getYC(i,j,k)- Ly/2)/Ly);
          // add the initial X perturbation
          xpert = grid->getXC(i, j, k) - Lx / 2;
          ypert = grid->getYC(i, j, k) - Ly / 2;
          exp_pert = exp(-(xpert / delta) * (xpert / delta) - (ypert / delta) * (ypert / delta));
          Bxc[i][j][k] += (B0x * pertX) * exp_pert * (-cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * ypert / delta - cos(M_PI * xpert / 10.0 / delta) * sin(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          Byc[i][j][k] += (B0x * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * xpert / delta + sin(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);

        }
 //   for (int is = 0; is < ns; is++)
 //     grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
  eq(Ex_rs, Ex, nxn, nyn, nzn);
  eq(Ey_rs, Ey, nxn, nyn, nzn);
  eq(Ez_rs, Ez, nxn, nyn, nzn);

  eq(Bx_rs, Bxn, nxn, nyn, nzn);
  eq(By_rs, Byn, nxn, nyn, nzn);
  eq(Bz_rs, Bzn, nxn, nyn, nzn);

  eq(Bxc_rs, Bxc, nxc, nyc, nzc);
  eq(Byc_rs, Byc, nxc, nyc, nzc);
  eq(Bzc_rs, Bzc, nxc, nyc, nzc);

  eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
  eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);

      SetLambda_Harris(grid, col);
      SetLambdaC_Harris(grid, col);
}
/*! initiliaze Harris plus background but with less shear a-la Fujimoto */
void EMfields3D::initHarrisNoVelShear(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  double pertX = 0.4;
  double xpert, ypert, exp_pert;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize GEM Challenge with Pertubation" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is])
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * ((rhoINIT[is] / (cosh((grid->getYN(i, j, k) - Ly / 2) / delta) * cosh((grid->getYN(i, j, k) - Ly / 2) / delta)))) / FourPI;
            else
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] * (2.0  + tanh((grid->getYN(i, j, k) - Ly / 2 - 2.0* delta) / delta)
                                                   - tanh((grid->getYN(i, j, k) - Ly / 2 + 2.0* delta) / delta) )/ 2.0/FourPI;
          }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          Bxn[i][j][k] = B0x * tanh((grid->getYN(i, j, k) - Ly / 2) / delta);
          // add the initial GEM perturbation
          // Bxn[i][j][k] += (B0x/10.0)*(M_PI/Ly)*cos(2*M_PI*grid->getXN(i,j,k)/Lx)*sin(M_PI*(grid->getYN(i,j,k)- Ly/2)/Ly );
          Byn[i][j][k] = B0y;   // - (B0x/10.0)*(2*M_PI/Lx)*sin(2*M_PI*grid->getXN(i,j,k)/Lx)*cos(M_PI*(grid->getYN(i,j,k)- Ly/2)/Ly);
          // add the initial X perturbation
          xpert = grid->getXN(i, j, k) - Lx / 2;
          ypert = grid->getYN(i, j, k) - Ly / 2;
          exp_pert = exp(-(xpert / delta) * (xpert / delta) - (ypert / delta) * (ypert / delta));
          Bxn[i][j][k] += (B0x * pertX) * exp_pert * (-cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * ypert / delta - cos(M_PI * xpert / 10.0 / delta) * sin(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          Byn[i][j][k] += (B0x * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * xpert / delta + sin(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          // guide field
          Bzn[i][j][k] = B0z;
        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          // Magnetic field
          Bxc[i][j][k] = B0x * tanh((grid->getYC(i, j, k) - Ly / 2) / delta);
          // add the initial GEM perturbation
          // Bxc[i][j][k] += (B0x/10.0)*(M_PI/Ly)*cos(2*M_PI*grid->getXC(i,j,k)/Lx)*sin(M_PI*(grid->getYC(i,j,k)- Ly/2)/Ly );
          Byc[i][j][k] = B0y;   // - (B0x/10.0)*(2*M_PI/Lx)*sin(2*M_PI*grid->getXC(i,j,k)/Lx)*cos(M_PI*(grid->getYC(i,j,k)- Ly/2)/Ly);
          // add the initial X perturbation
          xpert = grid->getXC(i, j, k) - Lx / 2;
          ypert = grid->getYC(i, j, k) - Ly / 2;
          exp_pert = exp(-(xpert / delta) * (xpert / delta) - (ypert / delta) * (ypert / delta));
          Bxc[i][j][k] += (B0x * pertX) * exp_pert * (-cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * ypert / delta - cos(M_PI * xpert / 10.0 / delta) * sin(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          Byc[i][j][k] += (B0x * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * xpert / delta + sin(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          // guide field
          Bzc[i][j][k] = B0z;
        }
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
  // This needs to be outside the main if because it needs to happen also in the case of restart
  for (int is = 0; is < ns; is++)
    grid->interpN2C(rhocs, is, rhons);
  //       Adds damping region padded near the edge of the y axis.
           double external_radius;
           double scale_decay;
           double r;
           for (int i=0; i < nxn; i++)
             for (int j=0; j < nyn; j++)
               for (int k=0; k < nzn; k++) {
                 Lambda[i][j][k]  = 0.0;
                     external_radius = Ly/20.;
                     scale_decay = external_radius/3.0;
                 r = sqrt( pow(grid->getYN(i,j,k)-Ly/2.0,2.0) );
                 if (r>Ly/2-external_radius) {
                   Lambda[i][j][k]  = 1.0* pow(tanh((r-(Ly/2-external_radius))/scale_decay),4.0);
                 }
                     external_radius = Lx/20.;
                     scale_decay = external_radius/3.0;
                 r = sqrt( pow(grid->getXN(i,j,k)-Lx/2.0,2.0) );
                 if (r>Lx/2-external_radius) {
                     Lambda[i][j][k]  = 1.0* pow(tanh((r-(Lx/2-external_radius))/scale_decay),4.0);
                 }
               }
}

void EMfields3D::initDoubleGEM(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  const double pertX = 0.1;  // changed from 0.0 
  const double pertGEM = 0.1; // changed from 0.0

  double globalx;
  double globaly;
  double globalz;

  const double coarsedx= grid->getDX();
  const double coarsedy= grid->getDY();  
  const double coarsedz= grid->getDZ();

  const double deltax= Lx/2.0;
  const double deltay= Ly/2.0;
 
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize DOUBLE GEM Challenge with Pertubation" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          globalx= grid->getXN(i, j, k) + coarsedx;
          globaly= grid->getYN(i, j, k) + coarsedy;
          globalz= grid->getZN(i, j, k) + coarsedz;
         
          double yB = globaly - .25 * Ly;
          double yT = globaly - .75 * Ly;
          double yBd = yB / delta;
          double yTd = yT / delta;

          double xB = globalx - .25 * Lx;
          double xT = globalx - .75 * Lx;
          double xBd = xB / delta;
          double xTd = xT / delta;
          
          double xpert;
          double ypert;
    
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is]) {
              double sech_yBd = 1. / cosh(yBd);
              double sech_yTd = 1. / cosh(yTd);
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] * sech_yBd * sech_yBd / FourPI;
              rhons[is][i][j][k] += qom[is] / fabs(qom[is]) * rhoINIT[is] * sech_yTd * sech_yTd / FourPI;
            }
            else
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          Bxn[i][j][k] = B0x * (-1.0 + tanh(yBd) + tanh(-yTd));
          // add the initial GEM perturbation
          Bxn[i][j][k] += 0.;
          Byn[i][j][k] = B0y;
          // add the initial X perturbation
         xpert = globalx- Lx/4;
         ypert = globaly- Ly/4;
         double deltax= Lx/2.0;
         double deltay= Ly/2.0;
         if (xpert < Lx/2 and ypert < Ly/2) {
           Bxn[i][j][k] +=(B0x*pertGEM)*(M_PI/deltay)*cos(2*M_PI*xpert/deltax)*sin(M_PI*ypert/deltay  );
           Byn[i][j][k] = B0y -(B0x*pertGEM)*(2*M_PI/deltax)*sin(2*M_PI*xpert/deltax)*cos(M_PI*ypert/deltay);
         }
         // add the second initial GEM perturbation
         xpert = globalx- 3*Lx/4;
         ypert = globaly- 3*Ly/4;
         if (xpert > Lx/2 and ypert > Ly/2) {
           Bxn[i][j][k] +=(B0x*pertGEM)*(M_PI/deltay)*cos(2*M_PI*xpert/deltax)*sin(M_PI*ypert/deltay  );
           Byn[i][j][k] = B0y -(B0x*pertGEM)*(2*M_PI/deltax)*sin(2*M_PI*xpert/deltax)*cos(M_PI*ypert/deltay);
         }
         double exp_pert;
         // add the initial X perturbation
         xpert = globalx- Lx/4;
         ypert = globaly- Ly/4;
         exp_pert = exp(-(xpert/delta)*(xpert/delta)-(ypert/delta)*(ypert/delta));
     
         Bxn[i][j][k] +=(B0x*pertX)*exp_pert*(
                      -cos(M_PI*xpert/10.0/delta)*cos(M_PI*ypert/10.0/delta)*2.0*ypert/delta
                      -cos(M_PI*xpert/10.0/delta)*sin(M_PI*ypert/10.0/delta)*M_PI/10.0
                      );
     
         Byn[i][j][k] +=(B0x*pertX)*exp_pert*(
                      cos(M_PI*xpert/10.0/delta)*cos(M_PI*ypert/10.0/delta)*2.0*xpert/delta
                      +sin(M_PI*xpert/10.0/delta)*cos(M_PI*ypert/10.0/delta)*M_PI/10.0
                      );
         // add the second initial X perturbation                                                                       
         xpert = globalx- 3*Lx/4;
         ypert = globaly- 3*Ly/4;
         exp_pert = exp(-(xpert/delta)*(xpert/delta)-(ypert/delta)*(ypert/delta));
     
         Bxn[i][j][k] +=(-B0x*pertX)*exp_pert*(
                 -cos(M_PI*xpert/10.0/delta)*cos(M_PI*ypert/10.0/delta)*2.0*ypert/delta
                 -cos(M_PI*xpert/10.0/delta)*sin(M_PI*ypert/10.0/delta)*M_PI/10.0
                 );
     
         Byn[i][j][k] +=(-B0x*pertX)*exp_pert*(
                 cos(M_PI*xpert/10.0/delta)*cos(M_PI*ypert/10.0/delta)*2.0*xpert/delta
                 +sin(M_PI*xpert/10.0/delta)*cos(M_PI*ypert/10.0/delta)*M_PI/10.0
                 );
         // guide field                                                                                                 
         Bzn[i][j][k] = B0z;
     
               // External field
         Bx_ext[i][j][k] = 0;
         By_ext[i][j][k] = 0;
         Bz_ext[i][j][k] = 0;
          
       }
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // initialize B on centers; same thing as on nodes but on centers

    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
     
    // end initialize B on centers 
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}


void EMfields3D::initDoublePeriodicHarrisWithGaussianHumpPerturbation(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  const double pertX = 0.2;
  const double deltax = 8. * delta;
  const double deltay = 4. * delta;
  double urms2;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize GEM Challenge with Pertubation" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
           double xM = grid->getXN(i, j, k) - .25 * Lx;
           double xMshift = grid->getXN(i, j, k) - .75 * Lx;

           double yB = grid->getYN(i, j, k) - .25 * Ly;
           double yT = grid->getYN(i, j, k) - .75 * Ly;
           double yBd = yB / delta;
           double yTd = yT / delta;
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is]) {
               double sech_yBd = 1. / cosh(yBd);
               double sech_yTd = 1. / cosh(yTd);
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is] * sech_yBd * sech_yBd / FourPI;
              rhons[is][i][j][k] += qom[is] / fabs(qom[is]) *rhoINIT[is] * sech_yTd * sech_yTd / FourPI;
            }
            else
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is] / FourPI;
          }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          Bxn[i][j][k] = B0x * (-1.0 + tanh(yBd) - tanh(yTd));
          // add the initial GEM perturbation
          Bxn[i][j][k] += 0.;
          Byn[i][j][k] = B0y;
          // add the initial X perturbation
           double xMdx = xM / deltax;
           double xMshiftdx = xMshift / deltax;
           double yBdy = yB / deltay;
           double yTdy = yT / deltay;
           double humpB = exp(-xMdx * xMdx - yBdy * yBdy);
          Bxn[i][j][k] -= (B0x * pertX) * humpB * cos(2 * M_PI * xM / Lx) * sin(M_PI * yB / Ly);
          Byn[i][j][k] += (B0x * pertX) * humpB * sin(2 * M_PI * xM / Lx) * cos(M_PI * yB / Ly);

          // add the second initial X perturbation
           double humpT = exp(-xMshiftdx * xMshiftdx - yTdy * yTdy);
          Bxn[i][j][k] += (B0x * pertX) * humpT * cos(2 * M_PI * xMshift / Lx) * sin(M_PI * yT / Ly);
          Byn[i][j][k] -= (B0x * pertX) * humpT * sin(2 * M_PI * xMshift / Lx) * cos(M_PI * yT / Ly);

          // guide field
          Bzn[i][j][k] = B0z;

    Bx_ext[i][j][k] = 0;
    By_ext[i][j][k] = 0;
    Bz_ext[i][j][k] = 0;
        }
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // initialize B on centers
    // initialize B on centers
  grid->interpN2C(Bxc,Bxn);
  grid->interpN2C(Byc,Byn);
  grid->interpN2C(Bzc,Bzn);
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
    // currents are used to calculate in the Maxwell's solver
     // The ion current is equal to 0 (all current is on electrons)
    for (int is=0; is < ns; is++) {
       for (int i=0; i < nxn; i++)
       for (int j=0; j < nyn; j++)
         for (int k=0; k < nzn; k++) {
           Jxs[is][i][j][k] = 0.0; // ion species is species 1
           Jys[is][i][j][k] = 0.0; // ion species is species 1
           Jzs[is][i][j][k] = 0.0; // ion species is species 1
         }
    }

     CurrentFromAmpere(vct, col, grid);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
    eq(Ex_rs, Ex, nxn, nyn, nzn);
    eq(Ey_rs, Ey, nxn, nyn, nzn);
    eq(Ez_rs, Ez, nxn, nyn, nzn);

    eq(Bx_rs, Bxn, nxn, nyn, nzn);
    eq(By_rs, Byn, nxn, nyn, nzn);
    eq(Bz_rs, Bzn, nxn, nyn, nzn);

    eq(Bxc_rs, Bxc, nxc, nyc, nzc);
    eq(Byc_rs, Byc, nxc, nyc, nzc);
    eq(Bzc_rs, Bzc, nxc, nyc, nzc);

    eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
    eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
    eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
    eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
    eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);

    eq(pXXsn_rs, Jxs, nxn, nyn, nzn, ns);
    eq(pYYsn_rs, Jys, nxn, nyn, nzn, ns);
    eq(pZZsn_rs, Jzs, nxn, nyn, nzn, ns);
    divide_multiply(pXXsn_rs, Jxs,rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pYYsn_rs, Jys,rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pZZsn_rs, Jzs,rhons, 1.0, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
    //grid->interpN2C(rhocs_rs, is, rhons_rs);
    //scale(Jxs_rs, u0[is], is, nxn, nyn, nzn);
    //scale(Jys_rs, v0[is], is, nxn, nyn, nzn);
    //scale(Jzs_rs, w0[is], is, nxn, nyn, nzn);
    urms2 = pow(uth[is],2.0);
    addscale(urms2, pXXsn_rs, rhons,  is, nxn, nyn, nzn);
    urms2 = pow(vth[is],2.0);
    addscale(urms2, pYYsn_rs, rhons,  is, nxn, nyn, nzn);
    urms2 = pow(wth[is],2.0);
    addscale(urms2, pZZsn_rs, rhons,  is, nxn, nyn, nzn);
  }

        SetLambda_Harris(grid, col);
        SetLambdaC_Harris(grid, col);
}

void EMfields3D::initDoublePeriodicHarrisDivFree(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // Same as initDoublePeriodicHarrisWithGaussianHumpPerturbation (Case = DoubleHarris), except that the
  // X-point perturbation is the curl of a flux function A_z, taken with the code's own curlN2C:
  // div(B) = 0 to round-off (the DoubleHarris perturbation has max|div B| ~ 0.017 B0x/d_i).
  //   A_z = psi0 [ exp(-xM^2/deltax^2) cos(kx xM) sech^2(yB/delta) - (same at the top sheet) ],  kx = 2 pi/Lx,
  //   B_pert = curl(A_z z) = (dA_z/dy, -dA_z/dx, 0).
  // The sech^2 profile in y is the sheet density profile: the perturbation current then falls off like the
  // sheet density, so the drift J_s/rho_s given by the particle loader stays bounded (the Gaussian hump in y
  // of DoubleHarris gives drifts > c a few d_i outside the sheet, where rho_s ~ 0).
  // psi0 is set so that max|dB_y| equals the max|dB_y| of the DoubleHarris perturbation (same X-line field).
  // Species currents: Harris drifts U_s = w0[s] (a velocity), not w0 * curl(B) as in CurrentFromAmpere.
  // perturbation localized in X
  const double pertX = 0.2;
  const double deltax = 8. * delta;
  const double deltay = 4. * delta;
  double urms2;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize double Harris with divergence-free perturbation" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }
    // densities (as in DoubleHarris), E = 0, flux function A_z of the perturbation on the nodes
    double dByOldMax = 0.0;
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          const double xM = grid->getXN(i, j, k) - .25 * Lx;
          const double xS = grid->getXN(i, j, k) - .75 * Lx;
          const double yB = grid->getYN(i, j, k) - .25 * Ly;
          const double yT = grid->getYN(i, j, k) - .75 * Ly;
          const double yBd = yB / delta;
          const double yTd = yT / delta;
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is]) {
              const double sech_yBd = 1. / cosh(yBd);
              const double sech_yTd = 1. / cosh(yTd);
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] * sech_yBd * sech_yBd / FourPI;
              rhons[is][i][j][k] += qom[is] / fabs(qom[is]) * rhoINIT[is] * sech_yTd * sech_yTd / FourPI;
            }
            else
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;

          // dB_y of the DoubleHarris perturbation, only to set the amplitude
          const double humpB = exp(-(xM / deltax) * (xM / deltax) - (yB / deltay) * (yB / deltay));
          const double humpT = exp(-(xS / deltax) * (xS / deltax) - (yT / deltay) * (yT / deltay));
          const double dByOld = (B0x * pertX) * (humpB * sin(2 * M_PI * xM / Lx) * cos(M_PI * yB / Ly)
                                               - humpT * sin(2 * M_PI * xS / Lx) * cos(M_PI * yT / Ly));
          dByOldMax = max(dByOldMax, fabs(dByOld));

          const double sechB = 1. / cosh(yBd);
          const double sechT = 1. / cosh(yTd);
          tempXN[i][j][k] = 0.0;
          tempYN[i][j][k] = 0.0;
          tempZN[i][j][k] = exp(-(xM / deltax) * (xM / deltax)) * cos(2 * M_PI * xM / Lx) * sechB * sechB
                          - exp(-(xS / deltax) * (xS / deltax)) * cos(2 * M_PI * xS / Lx) * sechT * sechT;

          Bx_ext[i][j][k] = 0;
          By_ext[i][j][k] = 0;
          Bz_ext[i][j][k] = 0;
        }
    communicateNodeBC(nxn, nyn, nzn, tempZN, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    // perturbation on the centers: curl of (0, 0, A_z) with psi0 = 1, then normalise max|dB_y| to the DoubleHarris value
    grid->curlN2C(tempXC, tempYC, tempZC, tempXN, tempYN, tempZN);
    double peak = 0.0;
    for (int i = 1; i < nxc - 1; i++)
      for (int j = 1; j < nyc - 1; j++)
        for (int k = 1; k < nzc - 1; k++)
          peak = max(peak, fabs(tempYC[i][j][k]));
    double gpeak, target;
    MPI_Allreduce(&peak, &gpeak, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&dByOldMax, &target, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    const double psi0 = (gpeak > 0.0) ? target / gpeak : 0.0;

    // B on the centers = Harris + guide field + perturbation; Harris depends on y only, so its discrete div is 0
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          const double yBd = (grid->getYC(i, j, k) - .25 * Ly) / delta;
          const double yTd = (grid->getYC(i, j, k) - .75 * Ly) / delta;
          Bxc[i][j][k] = B0x * (-1.0 + tanh(yBd) - tanh(yTd)) + psi0 * tempXC[i][j][k];
          Byc[i][j][k] = B0y + psi0 * tempYC[i][j][k];
          Bzc[i][j][k] = B0z;
        }
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    // B on the nodes from the centers (the reverse of DoubleHarris, where the nodes are set first)
    grid->interpC2N(Bxn, Bxc);
    grid->interpC2N(Byn, Byc);
    grid->interpC2N(Bzn, Bzc);
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    if (vct->getCartesian_rank() == 0)
      cout << "Divergence-free perturbation: psi0 = " << psi0 << " (max|dB_y| = " << target << ")" << endl;

    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);

    // Species currents of the Harris equilibrium (Daughton 2002, eqs. 2-3): each drifting species moves with
    // the uniform drift U_s = w0[s] (read as a velocity, as the decks give it), +U_s in the lower sheet and
    // -U_s in the upper one: J_s = q_s n_s U_s, so the loader drift J_s/rho_s is U_s everywhere.
    // The perturbation current is not given to the particles (as in the GEM setup).
    // Replaces CurrentFromAmpere, which reads w0 as a fraction of c curl(B)/4pi.
    for (int is = 0; is < ns; is++) {
      const double qsign = qom[is] / fabs(qom[is]);
      for (int i = 0; i < nxn; i++)
        for (int j = 0; j < nyn; j++)
          for (int k = 0; k < nzn; k++) {
            Jxs[is][i][j][k] = 0.0;
            Jys[is][i][j][k] = 0.0;
            Jzs[is][i][j][k] = 0.0;
            if (DriftSpecies[is]) {
              const double sechB = 1. / cosh((grid->getYN(i, j, k) - .25 * Ly) / delta);
              const double sechT = 1. / cosh((grid->getYN(i, j, k) - .75 * Ly) / delta);
              Jzs[is][i][j][k] = qsign * rhoINIT[is] / FourPI * w0[is] * (sechB * sechB - sechT * sechT);
            }
          }
    }

    // consistency checks against the Harris equilibrium, printed only
    if (vct->getCartesian_rank() == 0) {
      double jsum = 0.0, psum = 0.0;
      cout << "Harris species currents (Case = DoubleHarrisDivFree):" << endl;
      for (int is = 0; is < ns; is++) {
        if (!DriftSpecies[is]) continue;
        const double Ts = uth[is] * uth[is] / fabs(qom[is]);                 // T_s = m_s uth_s^2, m_s = 1/|qom_s|
        const double Uharris = 2.0 * Ts / (B0x * delta);                     // |U_s| = 2 c T_s / (|q_s| B0 delta)
        jsum += qom[is] / fabs(qom[is]) * rhoINIT[is] * w0[is];
        psum += rhoINIT[is] / FourPI * Ts;
        cout << "  species " << is << ": w0 = " << w0[is] << ", Harris |U_s| = 2 T_s/(B0x delta) = " << Uharris;
        if (fabs(fabs(w0[is]) - Uharris) > 0.01 * Uharris) cout << "   WARNING: |w0| differs by more than 1 %";
        if (u0[is] != 0.0 || v0[is] != 0.0) cout << "   WARNING: u0, v0 are ignored by this case";
        cout << endl;
      }
      // lower sheet centre: sum_s q_s n_s U_s against the Ampere current -c B0x/(4 pi delta)
      cout << "  sum_s q_s n_s U_s / (Ampere current of the Harris sheet) = " << jsum / (-B0x / delta) << "  (should be 1)" << endl;
      cout << "  n0 (Te + Ti) / (B0x^2 / 8 pi)                          = " << psum / (B0x * B0x / (2.0 * FourPI)) << "  (should be 1)" << endl;
      if (pertX != 0.0)
        cout << "  the perturbation current is not loaded on the particles" << endl;
    }
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
    eq(Ex_rs, Ex, nxn, nyn, nzn);
    eq(Ey_rs, Ey, nxn, nyn, nzn);
    eq(Ez_rs, Ez, nxn, nyn, nzn);

    eq(Bx_rs, Bxn, nxn, nyn, nzn);
    eq(By_rs, Byn, nxn, nyn, nzn);
    eq(Bz_rs, Bzn, nxn, nyn, nzn);

    eq(Bxc_rs, Bxc, nxc, nyc, nzc);
    eq(Byc_rs, Byc, nxc, nyc, nzc);
    eq(Bzc_rs, Bzc, nxc, nyc, nzc);

    eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
    eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
    eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
    eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
    eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);

    eq(pXXsn_rs, Jxs, nxn, nyn, nzn, ns);
    eq(pYYsn_rs, Jys, nxn, nyn, nzn, ns);
    eq(pZZsn_rs, Jzs, nxn, nyn, nzn, ns);
    divide_multiply(pXXsn_rs, Jxs,rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pYYsn_rs, Jys,rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pZZsn_rs, Jzs,rhons, 1.0, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
    //grid->interpN2C(rhocs_rs, is, rhons_rs);
    //scale(Jxs_rs, u0[is], is, nxn, nyn, nzn);
    //scale(Jys_rs, v0[is], is, nxn, nyn, nzn);
    //scale(Jzs_rs, w0[is], is, nxn, nyn, nzn);
    urms2 = pow(uth[is],2.0);
    addscale(urms2, pXXsn_rs, rhons,  is, nxn, nyn, nzn);
    urms2 = pow(vth[is],2.0);
    addscale(urms2, pYYsn_rs, rhons,  is, nxn, nyn, nzn);
    urms2 = pow(wth[is],2.0);
    addscale(urms2, pZZsn_rs, rhons,  is, nxn, nyn, nzn);
  }

        SetLambda_Harris(grid, col);
        SetLambdaC_Harris(grid, col);
}
void EMfields3D::initDoublePeriodicHarrisWithoutPerturbation(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // Same as initDoublePeriodicHarrisWithGaussianHumpPerturbation but with pertX = 0.0
  const double pertX = 0.0;
  const double deltax = 8. * delta;
  const double deltay = 4. * delta;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize GEM Challenge without Pertubation" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
           double xM = grid->getXN(i, j, k) - .25 * Lx;
           double xMshift = grid->getXN(i, j, k) - .75 * Lx;

           double yB = grid->getYN(i, j, k) - .25 * Ly;
           double yT = grid->getYN(i, j, k) - .75 * Ly;
           double yBd = yB / delta;
           double yTd = yT / delta;
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is]) {
               double sech_yBd = 1. / cosh(yBd);
               double sech_yTd = 1. / cosh(yTd);
              rhons[is][i][j][k] = rhoINIT[is] * sech_yBd * sech_yBd / FourPI;
              rhons[is][i][j][k] += rhoINIT[is] * sech_yTd * sech_yTd / FourPI;
            }
            else
              rhons[is][i][j][k] = rhoINIT[is] / FourPI;
          }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          Bxn[i][j][k] = B0x * (-1.0 + tanh(yBd) - tanh(yTd));
          // add the initial GEM perturbation
          Bxn[i][j][k] += 0.;
          Byn[i][j][k] = B0y;
          
          // guide field
          Bzn[i][j][k] = B0z;

      Bx_ext[i][j][k] = 0;
      By_ext[i][j][k] = 0;
      Bz_ext[i][j][k] = 0;
        }
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // initialize B on centers
    grid->interpN2C(Bxc,Bxn);
    grid->interpN2C(Byc,Byn);
    grid->interpN2C(Bzc,Bzn);
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}
void EMfields3D::initDoublePeriodicHarrisKappa(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // Perturbation localized in X (Gaussian hump to seed reconnection)
  const double pertX = 0.2;
  const double deltax = 8. * delta;
  const double deltay = 4. * delta;

  // Get kappa parameter
  double kappaValue = col->getK_Kappa(0);  // Use first species kappa value

  // Enforce kappa > 3/2 (distribution undefined for kappa <= 3/2)
  if (kappaValue <= 1.5) {
    if (vct->getCartesian_rank() == 0) {
      cout << "Warning: Kappa must be > 1.5. Using kappa = 2.0 instead." << endl;
    }
    kappaValue = 2.0;
  }

  // Create solver for kappa Harris sheet (solves the ODE from Fu & Hau 2005)
  KappaHarrisSolver solver(kappaValue);

  // The ODE gives Y'(∞) > 1 for finite kappa (Hau et al. 2023, Fig. 2b).
  // Do NOT normalize: the equilibrium requires B_far = B0x * Y'(∞).
  double Bnorm = solver.getAsymptoticB();  // for diagnostics only

  double urms2;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize Kappa-Distributed Double Harris Sheet" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness)  = " << delta << endl;
      cout << "Kappa                            = " << kappaValue << endl;
      cout << "B-field normalization Y'(inf)    = " << Bnorm << endl;
      cout << "Temperature factor (k/(k-3/2))   = " << kappaValue/(kappaValue - 1.5) << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }

    // Initialize fields at nodes
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
           double xM = grid->getXN(i, j, k) - .25 * Lx;
           double xMshift = grid->getXN(i, j, k) - .75 * Lx;

           // Distances from the two current sheets
           double yB = grid->getYN(i, j, k) - .25 * Ly;
           double yT = grid->getYN(i, j, k) - .75 * Ly;
           double zB = yB / delta;  // Normalized distance (bottom sheet)
           double zT = yT / delta;  // Normalized distance (top sheet)

          // Initialize density for each species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is]) {
              // Kappa density profile from ODE solution, Hau et al. Eq.(45)
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] * solver.getDensity(zB, 1.0) / FourPI;
              rhons[is][i][j][k] += qom[is] / fabs(qom[is]) * rhoINIT[is] * solver.getDensity(zT, 1.0) / FourPI;
            }
            else {
              // Background species: uniform density
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
            }
          }

          // Electric field (initially zero)
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;

          // Magnetic field - kappa profile from ODE (Hau et al. 2023, Fig. 2b)
          // The -1.0 in Maxwellian formula is -tanh(∞); for kappa, use -Y'(∞) = -Bnorm
          Bxn[i][j][k] = B0x * (-Bnorm + solver.getMagneticField(zB) - solver.getMagneticField(zT));

          Byn[i][j][k] = B0y;

          // Gaussian hump perturbation at bottom current sheet
           double xMdx = xM / deltax;
           double xMshiftdx = xMshift / deltax;
           double yBdy = yB / deltay;
           double yTdy = yT / deltay;
           double humpB = exp(-xMdx * xMdx - yBdy * yBdy);
          Bxn[i][j][k] -= (B0x * pertX) * humpB * cos(2 * M_PI * xM / Lx) * sin(M_PI * yB / Ly);
          Byn[i][j][k] += (B0x * pertX) * humpB * sin(2 * M_PI * xM / Lx) * cos(M_PI * yB / Ly);

          // Gaussian hump perturbation at top current sheet
           double humpT = exp(-xMshiftdx * xMshiftdx - yTdy * yTdy);
          Bxn[i][j][k] += (B0x * pertX) * humpT * cos(2 * M_PI * xMshift / Lx) * sin(M_PI * yT / Ly);
          Byn[i][j][k] -= (B0x * pertX) * humpT * sin(2 * M_PI * xMshift / Lx) * cos(M_PI * yT / Ly);

          // Guide field
          Bzn[i][j][k] = B0z;

          // External field (zero)
          Bx_ext[i][j][k] = 0;
          By_ext[i][j][k] = 0;
          Bz_ext[i][j][k] = 0;
        }
    // Communicate ghost nodes
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // Initialize B on centers
    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
    // Communicate ghost centers
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);

    // Initialize currents to zero (will be calculated from Ampere's law)
    for (int is=0; is < ns; is++) {
       for (int i=0; i < nxn; i++)
       for (int j=0; j < nyn; j++)
         for (int k=0; k < nzn; k++) {
           Jxs[is][i][j][k] = 0.0;
           Jys[is][i][j][k] = 0.0;
           Jzs[is][i][j][k] = 0.0;
         }
    }

    CurrentFromAmpere(vct, col, grid);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }

  // Save initial field values for reference
    eq(Ex_rs, Ex, nxn, nyn, nzn);
    eq(Ey_rs, Ey, nxn, nyn, nzn);
    eq(Ez_rs, Ez, nxn, nyn, nzn);

    eq(Bx_rs, Bxn, nxn, nyn, nzn);
    eq(By_rs, Byn, nxn, nyn, nzn);
    eq(Bz_rs, Bzn, nxn, nyn, nzn);

    eq(Bxc_rs, Bxc, nxc, nyc, nzc);
    eq(Byc_rs, Byc, nxc, nyc, nzc);
    eq(Bzc_rs, Bzc, nxc, nyc, nzc);

    eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
    eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
    eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
    eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
    eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);

  // Pressure tensor: P = n*u_bulk^2 + n*v_thermal^2
  // For kappa equilibrium, thermal velocity varies spatially for drift species:
  // T(z) = T0 * (kappa/(kappa-3/2)) * (1 + 2*Y(z)/kappa)
    eq(pXXsn_rs, Jxs, nxn, nyn, nzn, ns);
    eq(pYYsn_rs, Jys, nxn, nyn, nzn, ns);
    eq(pZZsn_rs, Jzs, nxn, nyn, nzn, ns);
    divide_multiply(pXXsn_rs, Jxs, rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pYYsn_rs, Jys, rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pZZsn_rs, Jzs, rhons, 1.0, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
    if (DriftSpecies[is]) {
      // Drift species: spatially varying temperature from kappa equilibrium
      // T(z) = uth^2 * (1 + 2*Y(z)/kappa)  [from pressure balance: T0*(k/(k-3/2)) cancels with a=(k-3/2)/k]
      for (int i = 0; i < nxn; i++)
        for (int j = 0; j < nyn; j++)
          for (int k = 0; k < nzn; k++) {
            double yB = grid->getYN(i, j, k) - .25 * Ly;
            double yT = grid->getYN(i, j, k) - .75 * Ly;
            double zB = yB / delta;
            double zT = yT / delta;
            double n1 = solver.getDensity(zB, 1.0);
            double n2 = solver.getDensity(zT, 1.0);
            double Y1 = solver.getVectorPotential(fabs(zB));
            double Y2 = solver.getVectorPotential(fabs(zT));
            double Tf1 = 1.0 + 2.0 * Y1 / kappaValue;
            double Tf2 = 1.0 + 2.0 * Y2 / kappaValue;
            double n_total = n1 + n2;
            double Tfactor = (n_total > 1e-30) ? (n1*Tf1 + n2*Tf2)/n_total : 0.5*(Tf1+Tf2);
            double T_uth = pow(uth[is], 2.0) * Tfactor;
            double T_vth = pow(vth[is], 2.0) * Tfactor;
            double T_wth = pow(wth[is], 2.0) * Tfactor;
            pXXsn_rs[is][i][j][k] += T_uth * rhons[is][i][j][k];
            pYYsn_rs[is][i][j][k] += T_vth * rhons[is][i][j][k];
            pZZsn_rs[is][i][j][k] += T_wth * rhons[is][i][j][k];
          }
    } else {
      // Background species: constant temperature
      urms2 = pow(uth[is],2.0);
      addscale(urms2, pXXsn_rs, rhons,  is, nxn, nyn, nzn);
      urms2 = pow(vth[is],2.0);
      addscale(urms2, pYYsn_rs, rhons,  is, nxn, nyn, nzn);
      urms2 = pow(wth[is],2.0);
      addscale(urms2, pZZsn_rs, rhons,  is, nxn, nyn, nzn);
    }
  }

        SetLambda_Harris(grid, col);
        SetLambdaC_Harris(grid, col);
}
void EMfields3D::initDoublePeriodicHarrisKappaWithoutPerturbation(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // No perturbation — uses ODE-solved kappa profiles (same as initDoublePeriodicHarrisKappa but pertX = 0)

  // Get kappa parameter
  double kappaValue = col->getK_Kappa(0);

  // Enforce kappa > 3/2 (distribution undefined for kappa <= 3/2)
  if (kappaValue <= 1.5) {
    if (vct->getCartesian_rank() == 0) {
      cout << "Warning: Kappa must be > 1.5. Using kappa = 2.0 instead." << endl;
    }
    kappaValue = 2.0;
  }

  // Create solver for kappa Harris sheet (solves the ODE from Fu & Hau 2005)
  KappaHarrisSolver solver(kappaValue);
  double Bnorm = solver.getAsymptoticB();  // for diagnostics only

  double urms2;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize Kappa-Distributed Double Harris Sheet (No Perturbation)" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness)  = " << delta << endl;
      cout << "Kappa                            = " << kappaValue << endl;
      cout << "B-field normalization Y'(inf)    = " << Bnorm << endl;
      cout << "Temperature factor (k/(k-3/2))   = " << kappaValue/(kappaValue - 1.5) << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }

    // Initialize fields at nodes
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
           // Distances from the two current sheets
           double yB = grid->getYN(i, j, k) - .25 * Ly;
           double yT = grid->getYN(i, j, k) - .75 * Ly;
           double zB = yB / delta;
           double zT = yT / delta;

          // Initialize density for each species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is]) {
              // Kappa density profile from ODE solution, Hau et al. Eq.(45)
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] * solver.getDensity(zB, 1.0) / FourPI;
              rhons[is][i][j][k] += qom[is] / fabs(qom[is]) * rhoINIT[is] * solver.getDensity(zT, 1.0) / FourPI;
            }
            else {
              // Background species: uniform density
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
            }
          }

          // Electric field (initially zero)
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;

          // Magnetic field - kappa profile from ODE (Hau et al. 2023, Fig. 2b)
          // The -1.0 in Maxwellian formula is -tanh(∞); for kappa, use -Y'(∞) = -Bnorm
          Bxn[i][j][k] = B0x * (-Bnorm + solver.getMagneticField(zB) - solver.getMagneticField(zT));
          Byn[i][j][k] = B0y;
          Bzn[i][j][k] = B0z;

          // External field (zero)
          Bx_ext[i][j][k] = 0;
          By_ext[i][j][k] = 0;
          Bz_ext[i][j][k] = 0;
        }
    // Communicate ghost nodes
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // Initialize B on centers
    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
    // Communicate ghost centers
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);

    // Initialize currents to zero (will be calculated from Ampere's law)
    for (int is=0; is < ns; is++) {
       for (int i=0; i < nxn; i++)
       for (int j=0; j < nyn; j++)
         for (int k=0; k < nzn; k++) {
           Jxs[is][i][j][k] = 0.0;
           Jys[is][i][j][k] = 0.0;
           Jzs[is][i][j][k] = 0.0;
         }
    }

    CurrentFromAmpere(vct, col, grid);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }

  // Save initial field values for reference
    eq(Ex_rs, Ex, nxn, nyn, nzn);
    eq(Ey_rs, Ey, nxn, nyn, nzn);
    eq(Ez_rs, Ez, nxn, nyn, nzn);

    eq(Bx_rs, Bxn, nxn, nyn, nzn);
    eq(By_rs, Byn, nxn, nyn, nzn);
    eq(Bz_rs, Bzn, nxn, nyn, nzn);

    eq(Bxc_rs, Bxc, nxc, nyc, nzc);
    eq(Byc_rs, Byc, nxc, nyc, nzc);
    eq(Bzc_rs, Bzc, nxc, nyc, nzc);

    eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
    eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
    eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
    eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
    eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);

  // Pressure tensor: P = n*u_bulk^2 + n*v_thermal^2
  // For kappa equilibrium, thermal velocity varies spatially for drift species
    eq(pXXsn_rs, Jxs, nxn, nyn, nzn, ns);
    eq(pYYsn_rs, Jys, nxn, nyn, nzn, ns);
    eq(pZZsn_rs, Jzs, nxn, nyn, nzn, ns);
    divide_multiply(pXXsn_rs, Jxs, rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pYYsn_rs, Jys, rhons, 1.0, nxn, nyn, nzn, ns);
    divide_multiply(pZZsn_rs, Jzs, rhons, 1.0, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
    if (DriftSpecies[is]) {
      for (int i = 0; i < nxn; i++)
        for (int j = 0; j < nyn; j++)
          for (int k = 0; k < nzn; k++) {
            double yB = grid->getYN(i, j, k) - .25 * Ly;
            double yT = grid->getYN(i, j, k) - .75 * Ly;
            double zB = yB / delta;
            double zT = yT / delta;
            double n1 = solver.getDensity(zB, 1.0);
            double n2 = solver.getDensity(zT, 1.0);
            double Y1 = solver.getVectorPotential(fabs(zB));
            double Y2 = solver.getVectorPotential(fabs(zT));
            double Tf1 = 1.0 + 2.0 * Y1 / kappaValue;
            double Tf2 = 1.0 + 2.0 * Y2 / kappaValue;
            double n_total = n1 + n2;
            double Tfactor = (n_total > 1e-30) ? (n1*Tf1 + n2*Tf2)/n_total : 0.5*(Tf1+Tf2);
            double T_uth = pow(uth[is], 2.0) * Tfactor;
            double T_vth = pow(vth[is], 2.0) * Tfactor;
            double T_wth = pow(wth[is], 2.0) * Tfactor;
            pXXsn_rs[is][i][j][k] += T_uth * rhons[is][i][j][k];
            pYYsn_rs[is][i][j][k] += T_vth * rhons[is][i][j][k];
            pZZsn_rs[is][i][j][k] += T_wth * rhons[is][i][j][k];
          }
    } else {
      urms2 = pow(uth[is],2.0);
      addscale(urms2, pXXsn_rs, rhons,  is, nxn, nyn, nzn);
      urms2 = pow(vth[is],2.0);
      addscale(urms2, pYYsn_rs, rhons,  is, nxn, nyn, nzn);
      urms2 = pow(wth[is],2.0);
      addscale(urms2, pZZsn_rs, rhons,  is, nxn, nyn, nzn);
    }
  }

        SetLambda_Harris(grid, col);
        SetLambdaC_Harris(grid, col);
}

/*! KAW Setup */
void EMfields3D::initKAWTurbulencePert(VirtualTopology3D * vct, Grid * grid, Collective *col, double mime, double TiTe) {
  // Phase-mixing setup: Fabio Bacchini, Francesco Pucci
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "-------------------------------------------" << endl;
      cout << "Initialize KAW Turbulence with Perturbation" << endl;
      cout << "-------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "-------------------------" << endl;
    }
    
    // Profile parameters
    double h = 0.2;
    double r = 10.;
    // Magnetic field parameters
    double B0 = B0x;
    double Bm = 2.*B0x;
    double alpha = (Bm-B0)*r/(2.*pow(2*h,r)*pow(1.+pow(2*h,-r),2));
    // Density parameters
    double betam = 0.5; // This is the ion beta at the centre
    double rhom = rhoINIT[0]/FourPI;
    double vthi = sqrt(betam*Bm*Bm/2./FourPI/rhom);
    double vthe = vthi*sqrt(mime/TiTe);
    double Ptot = Bm*Bm/2./FourPI + rhom*(vthi*vthi + vthe*vthe/mime);
    // Perturbation parameters
    double a = Bm/10.;

    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          double yN = grid->getYN(i, j, k);
          Bxn[i][j][k] = B0 + (Bm-B0)/(1.+pow((yN-Ly/2.)/Ly/h,r)) + alpha*pow(yN/Ly*2.-1,2);
          // initialize the density for species
          for (int is = 0; is < ns; is++)
             rhons[is][i][j][k] = (Ptot - Bxn[i][j][k]*Bxn[i][j][k]/2./FourPI)/(vthi*vthi+vthe*vthe/mime);
          // add the initial KAW perturbation
          double xN = grid->getXN(i, j, k);
          Byn[i][j][k] = 0.;
          Bzn[i][j][k] = a*cos(2.*M_PI/Lx*xN);
        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          // Magnetic field
          double yC = grid->getYC(i, j, k);
          Bxc[i][j][k] =  B0 + (Bm-B0)/(1.+pow((yC-Ly/2.)/Ly/h,r)) + alpha*pow(yC/Ly*2.-1,2);
          // add the initial perturbation
          double xC = grid->getXC(i, j, k);
          Byc[i][j][k] = 0.;
          Bzc[i][j][k] = a*cos(2.*M_PI/Lx*xC);
        }
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);

    // Now make E equal to Ohms law
    grid->curlC2N(tempXN,tempYN,tempZN,Bxc,Byc,Bzc); // here you calculate curl(B)
    communicateNodeBC(nxn, nyn, nzn, tempXN, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, tempYN, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, tempZN, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++)
          tempXC[i][j][k] = fabs(rhocs[0][i][j][k]);
    communicateCenterBC_P(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
    grid->gradC2N(tempX, tempY, tempZ, tempXC);
    communicateNodeBC(nxn, nyn, nzn, tempX, 2, 2, 2, 2, 1, 1, vct);
    communicateNodeBC(nxn, nyn, nzn, tempY, 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, tempZ, 2, 2, 2, 2, 2, 2, vct);
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // drift velocity
          double xN = grid->getXN(i, j, k);
          double yN = grid->getYN(i, j, k);
          double vdz = -a*cos(2.*M_PI/Lx*xN)/sqrt(4.*M_PI*(1.+1./mime)*fabs(rhons[0][i][j][k]));
          Ex[i][j][k] = tempYN[i][j][k]*Bzn[i][j][k]/4./M_PI/fabs(rhons[0][i][j][k]);
          Ey[i][j][k] = -vdz*Bxn[i][j][k] + ((tempZN[i][j][k]*Bxn[i][j][k])/4./M_PI - vthe*vthe*tempY[i][j][k])/fabs(rhons[0][i][j][k]);
          Ez[i][j][k] = -tempYN[i][j][k]*Bxn[i][j][k]/4./M_PI/fabs(rhons[0][i][j][k]);
        }
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

void EMfields3D::initKAWTurbulenceMulti(VirtualTopology3D * vct, Grid * grid, Collective *col, double mime, double TiTe, double * brms) {
  // Turbulence setup: Fabio Bacchini, Francesco Pucci
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "-------------------------------------------" << endl;
      cout << "    Initialize Multimode KAW Turbulence    " << endl;
      cout << "-------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "-------------------------" << endl;
    }
    
    // Profile parameters
    double h = 0.2;
    double r = 20.;
    // Magnetic field parameters
    double B0 = B0x;
    double Bm = 2.*B0x;
    double alpha = (Bm-B0)*r/(2.*pow(2*h,r)*pow(1.+pow(2*h,-r),2));
    // Density parameters
    double betam = 0.7; // This is the ion beta at the centre
    double rhom = rhoINIT[0]/FourPI;
    double vthi = sqrt(betam*Bm*Bm/2./FourPI/rhom);
    double vthe = vthi*sqrt(mime/TiTe);
    double Ptot = Bm*Bm/2./FourPI + rhom*(vthi*vthi + vthe*vthe/mime);
    // Perturbation parameters
    double a = Bm/10.;
    bool kperp = true;
    bool kobl = true;

    // Initialize magnetic perturbation first
    // Set Bz to 0
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++)
          Bzn[i][j][k] = 0.;
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++)
          Bzc[i][j][k] = 0.;
    // Make sure random numbers for phase angles are the same
    srand(1);
    double phi1[7][7], phi2[7][7];
    for (int n=-3; n<=3; n++) {
      int i=n+3;
      for (int m=-3; m<=3; m++) {
        int j=m+3;
        double kn = sqrt((double) n*n+m*m);
        if (kn>0. && kn<=3.) {
          phi1[i][j] = rand() / (double) RAND_MAX * 2.*M_PI;
          phi2[i][j] = rand() / (double) RAND_MAX * 2.*M_PI;
        }
      }
    }
    // Calculate superposition of dBz
    for (int n=-3; n<=3; n++) {
      int ii=n+3;
      double kx = 2.*M_PI/Lx * (double) n;
      if (kobl && n==0) continue;
      for (int m=-3; m<=3; m++) {
        int jj=m+3;
        double ky = 0.;
        if (kperp) ky = 2.*M_PI/Ly * (double) m;
        double kn = sqrt((double) n*n+m*m);
        if (kn>0. && kn<=3.) {
          // Perturbation B field on nodes
          for (int i = 0; i < nxn; i++)
            for (int j = 0; j < nyn; j++)
              for (int k = 0; k < nzn; k++) {
                double xN = grid->getXN(i, j, k);
                double yN = grid->getYN(i, j, k);
                Bzn[i][j][k] += cos(kx*xN + ky*yN + phi1[ii][jj]);
                Bzn[i][j][k] += cos(kx*xN + ky*yN + phi2[ii][jj]);
              }
          // Perturbation B field on centers
          for (int i = 0; i < nxc; i++)
            for (int j = 0; j < nyc; j++)
              for (int k = 0; k < nzc; k++) {
                double xC = grid->getXC(i, j, k);
                double yC = grid->getYC(i, j, k);
                Bzc[i][j][k] += cos(kx*xC + ky*yC + phi1[ii][jj]);
                Bzc[i][j][k] += cos(kx*xC + ky*yC + phi2[ii][jj]);
              }
        }
      }
    }
    // Normalize over rms
    // Nodes
    double bbrms = 0.;
    int nrms = 0;
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          bbrms += Bzn[i][j][k]*Bzn[i][j][k];
          nrms += 1;
        }
    double globalbrms = 0.;
    int globalnrms = 0;
    MPI_Allreduce(&bbrms, &globalbrms, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&nrms, &globalnrms, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    globalbrms = sqrt(globalbrms/(double) globalnrms);
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++)
          Bzn[i][j][k] *= a/globalbrms;
    // Centers
    bbrms = 0.;
    nrms = 0;
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          bbrms += Bzc[i][j][k]*Bzc[i][j][k];
    nrms += 1;
        }
    globalbrms = 0.;
    globalnrms = 0;
    MPI_Allreduce(&bbrms, &globalbrms, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&nrms, &globalnrms, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    globalbrms = sqrt(globalbrms/(double) globalnrms);
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++)
          Bzc[i][j][k] *= a/globalbrms;
    // Pass to particles
    *brms = globalbrms;

    // Add background fields
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          double yN = grid->getYN(i, j, k);
          Bxn[i][j][k] = B0 + (Bm-B0)/(1.+pow((yN-Ly/2.)/Ly/h,r)) + alpha*pow(yN/Ly*2.-1,2);
          Byn[i][j][k] = 0.;
          // initialize the density for species
          for (int is = 0; is < ns; is++)
            rhons[is][i][j][k] = (Ptot - Bxn[i][j][k]*Bxn[i][j][k]/2./FourPI)/(vthi*vthi+vthe*vthe/mime);
        }
    // Background fields on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          // Magnetic field
          double yC = grid->getYC(i, j, k);
          Bxc[i][j][k] =  B0 + (Bm-B0)/(1.+pow((yC-Ly/2.)/Ly/h,r)) + alpha*pow(yC/Ly*2.-1,2);
          Byc[i][j][k] = 0.;
        }
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);

    // Now make E equal to Ohms law
    grid->curlC2N(tempXN,tempYN,tempZN,Bxc,Byc,Bzc); // here you calculate curl(B)
    communicateNodeBC(nxn, nyn, nzn, tempXN, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, tempYN, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, tempZN, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++)
          tempXC[i][j][k] = fabs(rhocs[0][i][j][k]);
    communicateCenterBC_P(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
    grid->gradC2N(tempX, tempY, tempZ, tempXC);
    communicateNodeBC(nxn, nyn, nzn, tempX, 2, 2, 2, 2, 1, 1, vct);
    communicateNodeBC(nxn, nyn, nzn, tempY, 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, tempZ, 2, 2, 2, 2, 2, 2, vct);
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // drift velocity
          double xN = grid->getXN(i, j, k);
          double yN = grid->getYN(i, j, k);
          double vdz = -a*cos(2.*M_PI/Lx*xN)/sqrt(4.*M_PI*(1.+1./mime)*fabs(rhons[0][i][j][k]));
          Ex[i][j][k] = tempYN[i][j][k]*Bzn[i][j][k]/4./M_PI/fabs(rhons[0][i][j][k]);
          Ey[i][j][k] = -vdz*Bxn[i][j][k] + ((tempZN[i][j][k]*Bxn[i][j][k])/4./M_PI - vthe*vthe*tempY[i][j][k])/fabs(rhons[0][i][j][k]);
          Ez[i][j][k] = -tempYN[i][j][k]*Bxn[i][j][k]/4./M_PI/fabs(rhons[0][i][j][k]);
        }
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

/**
 *
 * Initialize the EM fields for shear velocity in fluid Finite Larmor Radius (FLR) equilibrium 
 * (Cerri et al. 2013)
 * The charge is set to 1/(4 pi) in order to satisfy the omega_pi = 1 . The 2 species have same charge
 * density to guarantee plasma neutrality
 * 
 */
void EMfields3D::initShearFlowFLR(VirtualTopology3D *vct, Grid *grid, Collective *col) {

  //--- Initialisation shear flow
  double Vshear;
  Vshear = col->getU0(0);

  //// START FROM HERE  /////////////////////////////////////
  //--- Gauss law
  double*** divE0c = newArr3(double,nxc,nyc,nzc);
  double*** divE0n = newArr3(double,nxn,nyn,nzc);
  
  //--- Needed for FLR corrections:
  double B0;
  B0 = sqrt(B0x*B0x+B0y*B0y+B0z*B0z);  // magnetic field amplitude
  
  //--- For FLR corrections (PARAMETERS)
  double gammae = 1.0;         //--- ISOTHERMAL ELECTRONS
  double gammaiperp = 2.0;     //--- IONS
  double gammaipar = 1.0;      //--- IONS
  double s3 = -1.0;            //--- +/-1 (Here -1 : Ux(y) or 1 : Uy(x))
  double Omega_ci = B0;        //--- Cf. normalisation qom = 1 for ions
  
  //--- For FLR corrections
  double power;
  double gammabar;
  double betae0, betae0bar;
  double betaiperp0, betaiperp0bar;
  double C0, Cinf;
  double vthperp, vthpar;
  double vthx, vthy;
  double ypos,ay,finf;  		//--- Used for both nodes and centers

  //  double **ypos=newArr(double,nyn,1);     //--- For FLR corrections
  //  double **ay=newArr(double,nyn,1);       //--- For FLR corrections
  //  double **finf=newArr(double,nyn,1);     //--- For FLR corrections finf(y)
  //  double **ypos_c=newArr(double,nyc,1);   //--- For FLR corrections               (on centers)
  //  double **ay_c=newArr(double,nyc,1);     //--- For FLR corrections               (on centers)
  //  double **finf_c=newArr(double,nyc,1);   //--- For FLR corrections finf(y)       (on centers)

  double Vthe, Vthi, qome, qomi;
  for (int is=0; is < ns; is++) {
    if (col->getQOM(is) > 0.0) {
      Vthi = col->getUth(is);   //--- ion thermal velocity (supposed isotropic far from velocity shear layer)
      qomi = col->getQOM(is);   //--- ion charge to mass ratio
    }
    else {
      Vthe = col->getUth(is);   //--- Electron thermal velocity (supposed isotropic far from velocity shear layer)
      qome = col->getQOM(is);   //--- Electron charge to mass ratio
    }
  }
  
  double TeTi; //--- Electron to ion temperature ratio from input file parameters
  TeTi = -qomi/qome * (Vthe/Vthi) * (Vthe/Vthi);
  double beta; //--- Ion plasma beta from input file parameters //--- ATTENTION HERE beta = beta_i!
  //--- since vth = kT/m in iPic3D,  
  //... beta = 2*(rho_Li / d_i)**2 
  
  beta = 2.0*(Vthi/B0)*(Vthi/B0);
  
  //******************************
  //--- For ion FLR corrections:
  gammabar  = gammae/gammaiperp - 1.0;
  betaiperp0 = beta;
  betae0 = TeTi*betaiperp0;
  betae0bar = betae0 / (1.0 + betae0 + betaiperp0);
  betaiperp0bar = betaiperp0 / (1.0 + betae0 + betaiperp0);
  C0 = 0.5*s3*betaiperp0bar*Vshear/(Omega_ci*delta);
  Cinf = C0/(1.0 + gammabar*betae0bar);
  //******************************
  
  if (restart1 ==0) {
    // initialize
    if (vct->getCartesian_rank() ==0) {
      cout << "---------------------------------" << endl;
      cout << "    Initialize velocity shear with FRL correction    " << endl;
      cout << "---------------------------------" << endl;
      cout << "B0x                              = " << B0x     << endl;
      cout << "B0y                              = " << B0y     << endl;
      cout << "B0z                              = " << B0z     << endl;
      cout << "Vshear                           = " << Vshear  << endl;
      for (int i=0; i < ns; i++)
              cout << "rho species " << i <<"   = " << rhoINIT[i] << endl;
      cout << "Electron thermal velocity        = " << Vthe << endl;
      cout << "Ion thermal velocity             = " << Vthi << endl;
      cout << "Temperature ration Te/Ti         = " << TeTi << endl;
      cout << "Ion plasma beta                  = " << beta << endl;
      cout << "-----------------------------------" << endl;
    }
    
    double jjx;
    //--- FOR EACH GRID NODE: B, E, speed
    for (int i=0; i <nxn; i++)
      for (int j=0; j <nyn; j++)
        for (int k=0; k <nzn; k++) {
          //******************************
          //--- For ion FLR corrections:
          ypos = grid->getYN(i,j,k);  //--- y-position on nodes
          ay = 1.0/pow((cosh((ypos -0.25*Ly)/delta)),2.0) - 1.0/pow((cosh((ypos-0.75*Ly)/delta)),2.0);  //--- ay profile (cf. dUxdy)
          finf = 1.0/(1.0 - Cinf*ay);
          //******************************
         
          //--- Initialize the magnetic field
          Bxn[i][j][k] = B0x;
          Byn[i][j][k] = B0y*sqrt(finf);  //--- FLR profile on magnetic field (if mag. field angle)
          Bzn[i][j][k] = B0z*sqrt(finf);  //--- FLR profile on magnetic field
         
          //--- Velocity drift (to calculate electric field)
          // Jx[i][j][k] = Vshear*(tanh((grid->getYN(i,j,k) - 0.5*Ly)/delta));
          // Jx[i][j][k] = Vshear*( tanh((grid->getYN(i,j,k) - 0.25*Ly)/delta) - tanh((grid->getYN(i,j,k) - 0.75*Ly)/delta) - 1.0 );  // KH dp
          jjx = Vshear*( tanh((grid->getYN(i,j,k) - 0.25*Ly)/delta) - tanh((grid->getYN(i,j,k) - 0.75*Ly)/delta) - 1.0 );  // KH dp
         
          //--- Initialize the electric field (ideal ohm's law)
          Ex[i][j][k] =  0.0;
          Ey[i][j][k] =  jjx*Bzn[i][j][k];
          Ez[i][j][k] =  0.0;
        } //--- End init fields mag, elec, speed
  
    //--- DivE for correcting rho
    grid->divN2C(divE0c,Ex,Ey,Ez);
    scale(divE0c,1.0/FourPI,nxc,nyc,nzc);
    grid->interpN2C(divE0c,divE0n);		
    //--- FOR EACH GRID NODE: density
    for (int i=0; i <nxn; i++)
      for (int j=0; j <nyn; j++)
        for (int k=0; k <nzn; k++) {
          //******************************
          //--- For ion FLR corrections:
          ypos = grid->getYN(i,j,k);  //--- y-position on nodes
          ay = 1.0/pow((cosh((ypos -0.25*Ly)/delta)),2.0) - 1.0/pow((cosh((ypos-0.75*Ly)/delta)),2.0);  //--- ay profile (cf. dUxdy)
          finf = 1.0/(1.0 - Cinf*ay);
          //******************************
          
          //--- Initialize the density to satisfy gauss (rho_i-rho_e = 1/4PI DIV.E), with FLR corrections
          power = 1.0/gammaiperp;
          for (int is=0; is < ns; is++) {
            if (col->getQOM(is) > 0.0) {      //--- Initialisation of ions density
              rhons[is][i][j][k] = rhoINIT[is]/FourPI;
              rhons[is][i][j][k] = rhons[is][i][j][k]*pow(finf,power);  //--- FLR corrections on density
            }
            else {                            //--- Initialisation of e- density
              rhons[is][i][j][k] = rhoINIT[is]/FourPI;
              rhons[is][i][j][k] = rhons[is][i][j][k]*pow(finf,power);  //--- FLR corrections on density
              rhons[is][i][j][k] = rhons[is][i][j][k] - divE0n[i][j][k];  //--- Gauss 
            }
          } //--- end density initialization
        }
          
    // communicate ghost
    //communicateNode(nxn,nyn,Bxn,vct);
    //communicateNode(nxn,nyn,Byn,vct);
    //communicateNode(nxn,nyn,Bzn,vct);
    
    //communicateNode(nxn,nyn,Ex,vct);
    //communicateNode(nxn,nyn,Ey,vct);
    //communicateNode(nxn,nyn,Ez,vct);
    
    // FOR EACH GRID CENTER
    for (int i=0; i <nxc; i++)
      for (int j=0; j <nyc; j++)
        for (int k=0; k <nzc; k++) {
          //******************************
          //--- For ion FLR corrections:
          ypos = grid->getYC(i,j,k);  //--- y-position on centers 
          ay = 1.0/pow((cosh((ypos -0.25*Ly)/delta)),2.0) - 1.0/pow((cosh((ypos-0.75*Ly)/delta)),2.0); 
          finf = 1.0/(1.0 - Cinf*ay);
          //******************************
          
          // Initialize the magnetic field
          Bxc[i][j][k] = B0x;
          Byc[i][j][k] = B0y*sqrt(finf);  //--- FLR profile on magnetic field (if mag. field angle)
          Bzc[i][j][k] = B0z*sqrt(finf);  //--- FLR profile on magnetic field
        }
  
    // communicate ghost
    //communicateCenter(nxc, nyc,Bxc,vct);
    //communicateCenter(nxc, nyc,Byc,vct);
    //communicateCenter(nxc, nyc,Bzc,vct);
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    
    for (int is=0 ; is<ns; is++)
      grid->interpN2C(rhocs,is,rhons);
  
  }
  else {
    init(vct,grid,col);  // use the fields from restart file
  }

  //	delArr4(divE0c,nxc,nyc,nzc);
  //	delArr4(divE0n,nxn,nyn,nzn);

}

void EMfields3D::initShearFlowFLRreflective(VirtualTopology3D *vct, Grid *grid, Collective *col) {

  //--- Initialisation shear flow for reflective BCs
  double Vshear;
  Vshear = col->getU0(0);

  //// START FROM HERE  /////////////////////////////////////
  //--- Gauss law
  double*** divE0c = newArr3(double,nxc,nyc,nzc);
  double*** divE0n = newArr3(double,nxn,nyn,nzc);
  
  //--- Needed for FLR corrections:
  double B0;
  B0 = sqrt(B0x*B0x+B0y*B0y+B0z*B0z);  // magnetic field amplitude
  
  //--- For FLR corrections (PARAMETERS)
  double gammae = 1.0;         //--- ISOTHERMAL ELECTRONS
  double gammaiperp = 2.0;     //--- IONS
  double gammaipar = 1.0;      //--- IONS
  double s3 = -1.0;            //--- +/-1 (Here -1 : Ux(y) or 1 : Uy(x))
  double Omega_ci = B0;        //--- Cf. normalisation qom = 1 for ions
  
  //--- For FLR corrections
  double power;
  double gammabar;
  double betae0, betae0bar;
  double betaiperp0, betaiperp0bar;
  double C0, Cinf;
  double vthperp, vthpar;
  double vthx, vthy;
  double ypos,ay,finf;  		//--- Used for both nodes and centers

  //  double **ypos=newArr(double,nyn,1);     //--- For FLR corrections
  //  double **ay=newArr(double,nyn,1);       //--- For FLR corrections
  //  double **finf=newArr(double,nyn,1);     //--- For FLR corrections finf(y)
  //  double **ypos_c=newArr(double,nyc,1);   //--- For FLR corrections               (on centers)
  //  double **ay_c=newArr(double,nyc,1);     //--- For FLR corrections               (on centers)
  //  double **finf_c=newArr(double,nyc,1);   //--- For FLR corrections finf(y)       (on centers)

  double Vthe, Vthi, qome, qomi;
  for (int is=0; is < ns; is++) {
    if (col->getQOM(is) > 0.0) {
      Vthi = col->getUth(is);   //--- ion thermal velocity (supposed isotropic far from velocity shear layer)
      qomi = col->getQOM(is);   //--- ion charge to mass ratio
    }
    else {
      Vthe = col->getUth(is);   //--- Electron thermal velocity (supposed isotropic far from velocity shear layer)
      qome = col->getQOM(is);   //--- Electron charge to mass ratio
    }
  }
  
  double TeTi; //--- Electron to ion temperature ratio from input file parameters
  TeTi = -qomi/qome * (Vthe/Vthi) * (Vthe/Vthi);
  double beta; //--- Ion plasma beta from input file parameters //--- ATTENTION HERE beta = beta_i!
  //--- since vth = kT/m in iPic3D,  
  //... beta = 2*(rho_Li / d_i)**2 
  
  beta = 2.0*(Vthi/B0)*(Vthi/B0);
  
  //******************************
  //--- For ion FLR corrections:
  gammabar  = gammae/gammaiperp - 1.0;
  betaiperp0 = beta;
  betae0 = TeTi*betaiperp0;
  betae0bar = betae0 / (1.0 + betae0 + betaiperp0);
  betaiperp0bar = betaiperp0 / (1.0 + betae0 + betaiperp0);
  C0 = 0.5*s3*betaiperp0bar*Vshear/(Omega_ci*delta);
  Cinf = C0/(1.0 + gammabar*betae0bar);
  //******************************
  
  if (restart1 ==0) {
    // initialize
    if (vct->getCartesian_rank() ==0) {
      cout << "---------------------------------" << endl;
      cout << "    Initialize velocity shear with FRL correction    " << endl;
      cout << "---------------------------------" << endl;
      cout << "B0x                              = " << B0x     << endl;
      cout << "B0y                              = " << B0y     << endl;
      cout << "B0z                              = " << B0z     << endl;
      cout << "Vshear                           = " << Vshear  << endl;
      for (int i=0; i < ns; i++)
              cout << "rho species " << i <<"   = " << rhoINIT[i] << endl;
      cout << "Electron thermal velocity        = " << Vthe << endl;
      cout << "Ion thermal velocity             = " << Vthi << endl;
      cout << "Temperature ration Te/Ti         = " << TeTi << endl;
      cout << "Ion plasma beta                  = " << beta << endl;
      cout << "-----------------------------------" << endl;
    }
    
    double jjx;
    //--- FOR EACH GRID NODE: B, E, speed
    for (int i=0; i <nxn; i++)
      for (int j=0; j <nyn; j++)
        for (int k=0; k <nzn; k++) {
          //******************************
          //--- For ion FLR corrections:
          ypos = grid->getYN(i,j,k);  //--- y-position on nodes
          ay = 1.0/pow((cosh((ypos -0.5*Ly)/delta)),2.0);  //--- ay profile (cf. dUxdy)
          finf = 1.0/(1.0 - Cinf*ay);
          //******************************
         
          //--- Initialize the magnetic field
          Bxn[i][j][k] = B0x;
          Byn[i][j][k] = B0y*sqrt(finf);  //--- FLR profile on magnetic field (if mag. field angle)
          Bzn[i][j][k] = B0z*sqrt(finf);  //--- FLR profile on magnetic field
         
          //--- Velocity drift (to calculate electric field)
          // Jx[i][j][k] = Vshear*(tanh((grid->getYN(i,j,k) - 0.5*Ly)/delta));
          // Jx[i][j][k] = Vshear*( tanh((grid->getYN(i,j,k) - 0.25*Ly)/delta) - tanh((grid->getYN(i,j,k) - 0.75*Ly)/delta) - 1.0 );  // KH dp
          jjx = Vshear*( tanh((grid->getYN(i,j,k) - 0.5*Ly)/delta) );  // KH dp
         
          //--- Initialize the electric field (ideal ohm's law)
          Ex[i][j][k] =  0.0;
          Ey[i][j][k] =  jjx*Bzn[i][j][k];
          Ez[i][j][k] =  0.0;
        } //--- End init fields mag, elec, speed
  
    //--- DivE for correcting rho
    grid->divN2C(divE0c,Ex,Ey,Ez);
    scale(divE0c,1.0/FourPI,nxc,nyc,nzc);
    grid->interpN2C(divE0c,divE0n);		
    //--- FOR EACH GRID NODE: density
    for (int i=0; i <nxn; i++)
      for (int j=0; j <nyn; j++)
        for (int k=0; k <nzn; k++) {
          //******************************
          //--- For ion FLR corrections:
          ypos = grid->getYN(i,j,k);  //--- y-position on nodes
          ay = 1.0/pow((cosh((ypos -0.5*Ly)/delta)),2.0);  //--- ay profile (cf. dUxdy)
          finf = 1.0/(1.0 - Cinf*ay);
          //******************************
          
          //--- Initialize the density to satisfy gauss (rho_i-rho_e = 1/4PI DIV.E), with FLR corrections
          power = 1.0/gammaiperp;
          for (int is=0; is < ns; is++) {
            if (col->getQOM(is) > 0.0) {      //--- Initialisation of ions density
              rhons[is][i][j][k] = rhoINIT[is]/FourPI;
              rhons[is][i][j][k] = rhons[is][i][j][k]*pow(finf,power);  //--- FLR corrections on density
            }
            else {                            //--- Initialisation of e- density
              rhons[is][i][j][k] = rhoINIT[is]/FourPI;
              rhons[is][i][j][k] = rhons[is][i][j][k]*pow(finf,power);  //--- FLR corrections on density
              rhons[is][i][j][k] = rhons[is][i][j][k] - divE0n[i][j][k];  //--- Gauss 
            }
          } //--- end density initialization
        }
          
    // communicate ghost
    //communicateNode(nxn,nyn,Bxn,vct);
    //communicateNode(nxn,nyn,Byn,vct);
    //communicateNode(nxn,nyn,Bzn,vct);
    
    //communicateNode(nxn,nyn,Ex,vct);
    //communicateNode(nxn,nyn,Ey,vct);
    //communicateNode(nxn,nyn,Ez,vct);
    
    // FOR EACH GRID CENTER
    for (int i=0; i <nxc; i++)
      for (int j=0; j <nyc; j++)
        for (int k=0; k <nzc; k++) {
          //******************************
          //--- For ion FLR corrections:
          ypos = grid->getYC(i,j,k);  //--- y-position on centers 
          ay = 1.0/pow((cosh((ypos -0.25*Ly)/delta)),2.0); 
          finf = 1.0/(1.0 - Cinf*ay);
          //******************************
          
          // Initialize the magnetic field
          Bxc[i][j][k] = B0x;
          Byc[i][j][k] = B0y*sqrt(finf);  //--- FLR profile on magnetic field (if mag. field angle)
          Bzc[i][j][k] = B0z*sqrt(finf);  //--- FLR profile on magnetic field
        }

    cout << "before" << Bxc[0][0][0] <<endl;

    // communicate ghost
    //communicateCenter(nxc, nyc,Bxc,vct);
    //communicateCenter(nxc, nyc,Byc,vct);
    //communicateCenter(nxc, nyc,Bzc,vct);
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    for (int is=0 ; is<ns; is++)
      grid->interpN2C(rhocs,is,rhons);
  
  }
  else {
    init(vct,grid,col);  // use the fields from restart file
  }

  //	delArr4(divE0c,nxc,nyc,nzc);
  //	delArr4(divE0n,nxn,nyn,nzn);

}


/*! initiliaze Cylindrical Annular Harris */
void EMfields3D::initAnnularHarris(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  double pertX = 0.4;
  double xpert, ypert, exp_pert;
  double urms2;
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize Annular Harris Challenge with Pertubation" << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
        if (DriftSpecies[i])
          cout << " DRIFTING " << endl;
        else
          cout << " BACKGROUND " << endl;
      }
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
            if (DriftSpecies[is])
            {
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *((rhoINIT[is] / (cosh((grid->getXN(i, j, k) - Lx / 2) / delta) * cosh((grid->getXN(i, j, k) - Lx / 2) / delta)))) / FourPI;
            }
              else
              {
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is] / FourPI;
              //if (grid->getYN(i, j, k) - Ly / 3 <0 && grid->getYN(i, j, k) - Ly / 4 >0 ) rhons[is][i][j][k] *=10;
              if ((grid->getYN(i, j, k) - delta *4.0  <0.0) && (fabs(grid->getXN(i, j, k) -Lx/2.) - delta *4.0  <0.0 ) )
                rhons[is][i][j][k] *=10;

              }
              }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
            // Magnetic field
          Bxn[i][j][k] = B0x;
          Byn[i][j][k] = B0y * tanh((grid->getXN(i, j, k) - Lx / 2) / delta);
        // add the initial X perturbation
          xpert = grid->getXN(i, j, k) - Lx / 2;
          ypert = grid->getYN(i, j, k) - delta *4.0;
          exp_pert = exp(-(xpert / delta) * (xpert / delta) - (ypert / delta) * (ypert / delta));
          Bxn[i][j][k] += (B0y * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * ypert / delta + cos(M_PI * xpert / 10.0 / delta) * sin(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          Byn[i][j][k] += (-B0y * pertX) * exp_pert * (cos(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * 2.0 * xpert / delta + sin(M_PI * xpert / 10.0 / delta) * cos(M_PI * ypert / 10.0 / delta) * M_PI / 10.0);
          if (DriftSpecies[0]) {
          // guide field
          if (grid->getXN(i, j, k)>0)
              Bzn[i][j][k] = B0z /  grid->getXN(i, j, k);
          else
            Bzn[i][j][k] = B0z /  dx *2.0;
          }
          else
          {
          //force free
          //Bzn[i][j][k] = B0z / pow(cosh((grid->getXN(i, j, k) - Lx / 2) / delta),2.0);
          Bzn[i][j][k] = sqrt( B0z *B0z + B0y*B0y - pow(Byn[i][j][k], 2.0) ) ;
          }
          //Put external perturbation to E as driver for reconnection
          Ex_ext[i][j][k] = E0x_ext;
          Ey_ext[i][j][k] = E0y_ext;
          Ez_ext[i][j][k] = E0z_ext * exp( - (ypert / delta) * (ypert / delta));;

        }
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Ex_ext, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Ey_ext, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Ez_ext, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);
    // initialize B on centers; same thing as on nodes but on centers

    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);

    // end initialize B on centers
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


    // currents are used to calculate in the Maxwell's solver
     // The ion current is equal to 0 (all current is on electrons)
     for (int i=0; i < nxn; i++)
       for (int j=0; j < nyn; j++)
         for (int k=0; k < nzn; k++)
              for (int is=0; is < ns; is++) {
           Jxs[is][i][j][k] = u0[is] * rhons[is][i][j][k]; // ion species is species 1
           Jys[is][i][j][k] = v0[is] * rhons[is][i][j][k]; // ion species is species 1
           Jzs[is][i][j][k] = w0[is] * rhons[is][i][j][k]; // ion species is species 1
         }
/*
     // calculate the electron current from
     eqValue(0.0,tempXN,nxn,nyn,nzn);
     eqValue(0.0,tempYN,nxn,nyn,nzn);
     eqValue(0.0,tempZN,nxn,nyn,nzn);
     grid->curlC2N(tempXN,tempYN,tempZN,Bxc,Byc,Bzc); // here you calculate curl(B)
     // all current is on electrons, calculated from Ampere's law
     for (int i=0; i < nxn; i++)
       for (int j=0; j < nyn; j++)
         for (int k=0; k < nzn; k++) {  // electrons are species 0
          Jxs[0][i][j][k] += c*tempXN[i][j][k]/FourPI; // ion species is species 1
           Jys[0][i][j][k] += c*tempYN[i][j][k]/FourPI; // ion species is species 1
           Jzs[0][i][j][k] += c*tempZN[i][j][k]/FourPI; // ion species is species 1
         }

*/
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
  eq(Ex_rs, Ex, nxn, nyn, nzn);
  eq(Ey_rs, Ey, nxn, nyn, nzn);
  eq(Ez_rs, Ez, nxn, nyn, nzn);

  eq(Bx_rs, Bxn, nxn, nyn, nzn);
  eq(By_rs, Byn, nxn, nyn, nzn);
  eq(Bz_rs, Bzn, nxn, nyn, nzn);

  eq(Bxc_rs, Bxc, nxc, nyc, nzc);
  eq(Byc_rs, Byc, nxc, nyc, nzc);
  eq(Bzc_rs, Bzc, nxc, nyc, nzc);

  eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
  eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
    eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
    eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
    eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);
    eq(pXXsn_rs, rhons, nxn, nyn, nzn, ns);
    eq(pYYsn_rs, rhons, nxn, nyn, nzn, ns);
    eq(pZZsn_rs, rhons, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
    //grid->interpN2C(rhocs_rs, is, rhons_rs);
    if (!DriftSpecies[is]) {
    double uniform_density= qom[is] / fabs(qom[is]) *rhoINIT[is] / FourPI;
  eqValue(uniform_density, pXXsn_rs[is],nxn, nyn, nzn);
  eqValue(uniform_density, pYYsn_rs[is],nxn, nyn, nzn);
  eqValue(uniform_density, pZZsn_rs[is],nxn, nyn, nzn);
    }
    urms2 = pow(u0[is],2.0)+pow(uth[is],2.0);
    scale(pXXsn_rs, urms2, is, nxn, nyn, nzn);
    urms2 = pow(v0[is],2.0)+pow(vth[is],2.0);
    scale(pYYsn_rs, urms2, is, nxn, nyn, nzn);
    urms2 = pow(w0[is],2.0)+pow(wth[is],2.0);
    scale(pZZsn_rs, urms2, is, nxn, nyn, nzn);
  }

           double external_radius;
           double scale_decay;
           double r;

           for (int i=0; i < nxn; i++)
             for (int j=0; j < nyn; j++)
               for (int k=0; k < nzn; k++) {
                 Lambda[i][j][k]  = 0.0;
                 if (!col->getPERIODICY()) {
                     external_radius = col->getL_square();
                     scale_decay = external_radius/10.0;
                 //r = sqrt( pow(grid->getYN(i,j,k)-Ly/2.0,2.0) );
                 //if (r>Ly/2-external_radius)
                 //  Lambda[i][j][k]  = pow(tanh((r-(Ly/2-external_radius))/scale_decay),1.0);
                     r = grid->getYN(i,j,k);
                     Lambda[i][j][k] += bspline2( r / dy / 5.0 ,true);
                     r= (Ly - grid->getYN(i,j,k));
                     Lambda[i][j][k] += bspline2( r / dy / 5.0 ,true);

                 }
                 
                 if (!col->getPERIODICX()) {
                     external_radius = col->getL_square();
                     scale_decay = external_radius/10.0;
                 //r = sqrt( pow(grid->getXN(i,j,k)-Lx/2.0,2.0) );
                 //if (r>Lx/2-external_radius) {
   //                Lambda[i][j][k]  = pow(tanh((r-(Lx/2-external_radius))/scale_decay),1.0);
                 r = grid->getXN(i,j,k);
                 Lambda[i][j][k] += bspline2( r / dx / 5.0 ,true);
                 r= (Lx - grid->getXN(i,j,k));
                 Lambda[i][j][k] += bspline2( r / dx / 5.0 ,true);

                 }
}


           grid->interpN2C(LambdaC, Lambda);
}
//Initializes the vacuum fields for Magnetic mirror.
void EMfields3D::initMirror(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize magnetic mirror" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B0x                              = " << B0x << endl;
    cout << "B0y                              = " << B0y << endl;
    cout << "B0z                              = " << B0z << endl;
  }
  Fext = 1;
  setBext_Mirror(vct, grid, col);
  MPI_Barrier(MPI_COMM_WORLD);

  //char BlogName[256];
  //sprintf(BlogName, "/home/aws/VacuumB.%d.csv", vct->getCartesian_rank());
  //FILE *Blog = fopen(BlogName, "w");
  //fprintf(Blog, "x,y,z,Bx,By,Bz\n");

  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }

  SetLambda(grid, col);

}

// Initilaize field for tangential discontinuity
void EMfields3D::tangential_discontinuity(VirtualTopology3D * vct, Grid * grid, Collective *col) {
 
  double globalx;
  double globaly;
  double globalz;

  const double coarsedx= grid->getDX();
  const double coarsedy= grid->getDY();  
  const double coarsedz= grid->getDZ();

  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize TD "                         << endl;
      cout << "------------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "-------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
    globalx= grid->getXN(i, j, k) + coarsedx;
    globaly= grid->getYN(i, j, k) + coarsedy;
    globalz= grid->getZN(i, j, k) + coarsedz;
         
          double xB = .25 * Lx;
    double xT = .75 * Lx;
       
              
          // initialize the density for species
          for (int is = 0; is < ns; is++) 
              {
               if (globalx <= xB || globalx >= xT)
                  {
                   rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is]/FourPI;
                  }
               else
                  {
                   rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is]/(10*FourPI);
                  }
              }
          // electric field
          Ex[i][j][k] = 0.0;
          Ey[i][j][k] = 0.0;
          Ez[i][j][k] = 0.0;
          // Magnetic field
          Bxn[i][j][k] = B0x;
          Byn[i][j][k] = B0y;
          if (globalx <= xB || globalx >= xT)
             {
              Bzn[i][j][k] = B0z;
             }
          else
             {
              Bzn[i][j][k] = 1.5*B0z;
             }
    Bx_ext[i][j][k] = 0;
    By_ext[i][j][k] = 0;
    Bz_ext[i][j][k] = 0;
        }
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    // initialize B on centers
    // initialize B on centers
  grid->interpN2C(Bxc,Bxn);
  grid->interpN2C(Byc,Byn);
  grid->interpN2C(Bzc,Bzn);
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

//Initializes the vacuum fields for EMC2.
void EMfields3D::initWB8(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize two coils" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B0x                              = " << B0x << endl;
    cout << "B0y                              = " << B0y << endl;
    cout << "B0z                              = " << B0z << endl;
  }
  Fext = 1;
  double distance;

  //char BlogName[256];
  //sprintf(BlogName, "/home/aws/VacuumB.%d.csv", vct->getCartesian_rank());
  //FILE *Blog = fopen(BlogName, "w");
  //fprintf(Blog, "x,y,z,Bx,By,Bz\n");
  

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
         }
         Ex[i][j][k] = 0.0;
         Ey[i][j][k] = 0.0;
         Ez[i][j][k] = 0.0;
      }
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);
  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  // External B field
  setBext_2coils(vct, grid, col);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }

  SetLambda(grid,  col);
  setPotentialWell(grid, col);

}

//Initializes the vacuum fields for EMC2 (picket fence).
void EMfields3D::initPicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize picket fence" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B0x                              = " << B0x << endl;
    cout << "B0y                              = " << B0y << endl;
    cout << "B0z                              = " << B0z << endl;
  }
  Fext = 1;
   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
         }
         Ex[i][j][k] = 0.0;
         Ey[i][j][k] = 0.0;
         Ez[i][j][k] = 0.0;
      }
    }
  }

  setBext_PicketFence(vct, grid, col);

  MPI_Barrier(MPI_COMM_WORLD);
  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }

  // Set Lambda
  SetLambdaCylinderY(grid, col);

  // External field created by cylindrical grids
  setPotentialWell(grid, col);
  setPotGridFields(grid, col);
}

//Initializes the vacuum fields for EMC2 (finite picket fence).
void EMfields3D::initClosedPicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize closed picket fence" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B0x                              = " << B0x << endl;
    cout << "B0y                              = " << B0y << endl;
    cout << "B0z                              = " << B0z << endl;
  }
  Fext = 1;
   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is] / FourPI;
         }
         Ex[i][j][k] = 0.0;
         Ey[i][j][k] = 0.0;
         Ez[i][j][k] = 0.0;
      }
    }
  }

  setBext_ClosedPicketFence(vct, grid, col);

  MPI_Barrier(MPI_COMM_WORLD);
  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }

  // Set Lambda
  SetLambdaCylinderY(grid, col);

  // External field created by cylindrical grids
  setPotentialWell(grid, col);
  setPotGridFields(grid, col);
}

//Initializes the vacuum fields for EMC2 (finite picket fence).
void EMfields3D::initClosedMirror(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize closed mirror" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B0x                              = " << B0x << endl;
    cout << "B0y                              = " << B0y << endl;
    cout << "B0z                              = " << B0z << endl;
  }
  Fext = 1;
   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is] / FourPI;
         }
         Ex[i][j][k] = 0.0;
         Ey[i][j][k] = 0.0;
         Ez[i][j][k] = 0.0;
      }
    }
  }

  setBext_ClosedMirror(vct, grid, col);

  MPI_Barrier(MPI_COMM_WORLD);
  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }

  // Set Lambda
  SetLambdaCylinderY(grid, col);

  // External field created by cylindrical grids
  setPotentialWell(grid, col);
  setPotGridFields(grid, col);
}

void EMfields3D::initInfinityMirror(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize infinity magnetic mirror" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B0x                              = " << B0x << endl;
    cout << "B0y                              = " << B0y << endl;
    cout << "B0z                              = " << B0z << endl;
  }
  Fext = 1;
   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is] / FourPI;
         }
         Ex[i][j][k] = 0.0;
         Ey[i][j][k] = 0.0;
         Ez[i][j][k] = 0.0;
      }
    }
  }

  setBext_InfinityMirror(vct, grid, col);

  MPI_Barrier(MPI_COMM_WORLD);
  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }

  // Set Lambda
  SetLambdaCylinderY(grid, col);

  // External field created by cylindrical grids
  setPotentialWell(grid, col);
  setPotGridFields(grid, col);
}

//Initializes the vacuum fields for EMC2. 6 coils
void EMfields3D::initWB8_6(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize six coils" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B0x                              = " << B0x << endl;
    cout << "B0y                              = " << B0y << endl;
    cout << "B0z                              = " << B0z << endl;
  }
  Fext = 1;
  double distance;

  //char BlogName[256];
  //sprintf(BlogName, "/home/aws/VacuumB.%d.csv", vct->getCartesian_rank());
  //FILE *Blog = fopen(BlogName, "w");
  //fprintf(Blog, "x,y,z,Bx,By,Bz\n");

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = qom[is] / fabs(qom[is]) *rhoINIT[is] / FourPI;
         }
         Ex[i][j][k] = 0.0;
         Ey[i][j][k] = 0.0;
         Ez[i][j][k] = 0.0;
      }
    }
  }

  // External B field
  setBext_6coils(vct, grid, col);

  MPI_Barrier(MPI_COMM_WORLD);
  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }
  SetLambda(grid, col);
}

/*! Init ForceFreeWithGaussianHumpPerturbation */
void EMfields3D::initForceFree(VirtualTopology3D * vct, Grid * grid, Collective *col) {
    // perturbation localized in X
    double pertX = 0.4 * 0.0;
      const double deltax = 8.*delta;
      const double deltay = 4.*delta;
    double urms2;

    if (restart1 == 0) {

    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "----------------------------------------" << endl;
      cout << "Initialize Force Free with Perturbation" << endl;
      cout << "----------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
      }
      cout << "Smoothing Factor = " << Smooth << endl;
      cout << "-------------------------" << endl;
    }
    double deltaT = delta; // / 10.0;
    for (int i=0; i < nxn; i++)
        for (int j=0; j < nyn; j++)
            for (int k=0; k < nzn; k++) {
                 double xM = grid->getXN(i,j,k)- .5*Lx;
                 double yB = grid->getYN(i,j,k) - .25*Ly;
                 double yT = grid->getYN(i,j,k) - .75*Ly;
                 double yBd = yB/delta;
                 double yTd = yT/delta;
                 double xctr = Lx/2.0;
                 double yctr = Ly/2.0;
                 double kx = M_PI *2.0/Lx;
                 double ky = M_PI *2.0/Ly;
                // initialize the density for species
                for (int is=0; is < ns; is++) {
                        rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is]/FourPI;
                }
                // electric field
                Ex[i][j][k] =  0.0;
                Ey[i][j][k] =  0.0;
                Ez[i][j][k] =  0.0;
                // Magnetic field
                Bxn[i][j][k] = B0x*(-1.0+tanh(yBd)-tanh(yTd));
                Byn[i][j][k] = B0y;
                // add the initial X perturbation
                 double xMdx = xM/deltax;
                 double yBdy = yB/deltay;
                 double yTdy = yT/deltay;
                 double humpB = exp(-xMdx*xMdx-yBdy*yBdy);
                Bxn[i][j][k] -=(B0x*pertX)*humpB*(2.0*yBdy);
                Byn[i][j][k] +=(B0x*pertX)*humpB*(2.0*xMdx);

                // guide field
                Bzn[i][j][k] = sqrt( B0z *B0z + B0x*B0x - pow(Bxn[i][j][k], 2.0) ) ;
                /*
                double dyBxArrL =B0x / pow(cosh(yBd),2.0) / delta;
                double dyBxArrR = - B0x / pow(cosh(yTd),2.0) / deltaT;
                double dyBxArr=dyBxArrL + dyBxArrR;
                double dyBzArr = - Bxn[i][j][k] * dyBxArr / Bzn[i][j][k];
                Jxs[0][i][j][k] = -dyBzArr / FourPI;
                Jys[0][i][j][k] = 0.0; // ion species is species 1
                Jzs[0][i][j][k] = dyBxArr / FourPI;
                */
                // external electric field
                Ex_ext[i][j][k] =  E0x_ext/kx*sin(kx*(grid->getXN(i,j,k)-xctr))*cos(ky*(grid->getYN(i,j,k)-yctr));
                Ey_ext[i][j][k] =  -E0y_ext/ky*cos(kx*(grid->getXN(i,j,k)-xctr))*sin(ky*(grid->getYN(i,j,k)-yctr));
                Ez_ext[i][j][k] =  E0z_ext;

                // external magnetic field
                Bx_ext[i][j][k] =  B0x_ext;
                By_ext[i][j][k] =  B0y_ext;
                Bz_ext[i][j][k] =  B0z_ext;
            }
    // communicate ghost
    communicateNodeBC(nxn, nyn, nzn, Bxn, 1, 1, 2, 2, 1, 1, vct);
    communicateNodeBC(nxn, nyn, nzn, Byn, 1, 1, 1, 1, 1, 1, vct);
    communicateNodeBC(nxn, nyn, nzn, Bzn, 1, 1, 2, 2, 1, 1, vct);
    // initialize B on centers
    grid->interpN2C(Bxc, Bxn);
    grid->interpN2C(Byc, Byn);
    grid->interpN2C(Bzc, Bzn);
    // communicate ghost
    communicateCenterBC(nxc, nyc, nzc, Bxc, 2, 2, 2, 2, 2, 2, vct);
    communicateCenterBC(nxc, nyc, nzc, Byc, 1, 1, 1, 1, 1, 1, vct);
    communicateCenterBC(nxc, nyc, nzc, Bzc, 2, 2, 2, 2, 2, 2, vct);

    // currents are used to calculate in the Maxwell's solver
     // The ion current is equal to 0 (all current is on electrons)
    for (int is=0; is < ns; is++) {
       for (int i=0; i < nxn; i++)
       for (int j=0; j < nyn; j++)
         for (int k=0; k < nzn; k++) {
           Jxs[is][i][j][k] = 0.0; // ion species is species 1
           Jys[is][i][j][k] = 0.0; // ion species is species 1
           Jzs[is][i][j][k] = 0.0; // ion species is species 1
         }
    }

     CurrentFromAmpere(vct, col, grid);
     // calculate the electron current from
 /*    eqValue(0.0,tempXN,nxn,nyn,nzn);
     eqValue(0.0,tempYN,nxn,nyn,nzn);
     eqValue(0.0,tempZN,nxn,nyn,nzn);
     grid->curlC2N(tempXN,tempYN,tempZN,Bxc,Byc,Bzc); // here you calculate curl(B)
     // all current is on electrons, calculated from Ampere's law
     for (int i=0; i < nxn; i++)
       for (int j=0; j < nyn; j++)
         for (int k=0; k < nzn; k++) {  // electrons are species 0
           Jxs[0][i][j][k] = c*tempXN[i][j][k]/FourPI; // ion species is species 1
           Jys[0][i][j][k] = c*tempYN[i][j][k]/FourPI; // ion species is species 1
           Jzs[0][i][j][k] = c*tempZN[i][j][k]/FourPI; // ion species is species 1
         }
*/

    for (int is=0 ; is<ns; is++)
        grid->interpN2C(rhocs,is,rhons);
} else {
  init(vct, grid, col);  // use the fields from restart file
}
  eq(Ex_rs, Ex, nxn, nyn, nzn);
  eq(Ey_rs, Ey, nxn, nyn, nzn);
  eq(Ez_rs, Ez, nxn, nyn, nzn);

  eq(Bx_rs, Bxn, nxn, nyn, nzn);
  eq(By_rs, Byn, nxn, nyn, nzn);
  eq(Bz_rs, Bzn, nxn, nyn, nzn);

  eq(Bxc_rs, Bxc, nxc, nyc, nzc);
  eq(Byc_rs, Byc, nxc, nyc, nzc);
  eq(Bzc_rs, Bzc, nxc, nyc, nzc);

  eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
  eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
  eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
  eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
  eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);

  eq(pXXsn_rs, Jxs, nxn, nyn, nzn, ns);
  eq(pYYsn_rs, Jys, nxn, nyn, nzn, ns);
  eq(pZZsn_rs, Jzs, nxn, nyn, nzn, ns);
  divide_multiply(pXXsn_rs, Jxs,rhons, 1.0, nxn, nyn, nzn, ns);
  divide_multiply(pYYsn_rs, Jys,rhons, 1.0, nxn, nyn, nzn, ns);
  divide_multiply(pZZsn_rs, Jzs,rhons, 1.0, nxn, nyn, nzn, ns);
for (int is = 0; is < ns; is++) {
  //grid->interpN2C(rhocs_rs, is, rhons_rs);
  //scale(Jxs_rs, u0[is], is, nxn, nyn, nzn);
  //scale(Jys_rs, v0[is], is, nxn, nyn, nzn);
  //scale(Jzs_rs, w0[is], is, nxn, nyn, nzn);
  urms2 = pow(uth[is],2.0);
  addscale(urms2, pXXsn_rs, rhons,  is, nxn, nyn, nzn);
  urms2 = pow(vth[is],2.0);
  addscale(urms2, pYYsn_rs, rhons,  is, nxn, nyn, nzn);
  urms2 = pow(wth[is],2.0);
  addscale(urms2, pZZsn_rs, rhons,  is, nxn, nyn, nzn);
}

    SetLambda_Harris(grid, col);
    SetLambdaC_Harris(grid, col);
}

/*! NEW Init ForceFreeWithGaussianHumpPerturbation  Modified */
void EMfields3D::initForceFreeOld(VirtualTopology3D * vct, Grid * grid, Collective *col) {
    // perturbation localized in X
  double xMdx, yBdy, yTdy,humpB ;
  double xM, yB ,yT ,yBd ,yTd;
    double pertX = 0.4 * 0.0;
      const double deltax = 8.*delta;
      const double deltay = 4.*delta;
    double urms2;

    if (restart1 == 0) {

    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "----------------------------------------" << endl;
      cout << "Initialize Force Free with Perturbation" << endl;
      cout << "----------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      cout << "Delta (current sheet thickness) = " << delta << endl;
      for (int i = 0; i < ns; i++) {
        cout << "rho species " << i << " = " << rhoINIT[i];
      }
      cout << "Smoothing Factor = " << Smooth << endl;
      cout << "-------------------------" << endl;
    }
    double deltaT = delta; /// 10.0;
    for (int i=0; i < nxn; i++)
        for (int j=0; j < nyn; j++)
            for (int k=0; k < nzn; k++) {
                  xM = grid->getXN(i,j,k)- .5*Lx;
                  yB = grid->getYN(i,j,k) - .25*Ly;
                  yT = grid->getYN(i,j,k) - .75*Ly;
                  yBd = yB/delta;
                  yTd = yT/deltaT;
                // initialize the density for species
                for (int is=0; is < ns; is++) {
                        rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is]/FourPI;
                        Jxs[is][i][j][k] = 0.0; // ion species is species 1
                        Jys[is][i][j][k] = 0.0; // ion species is species 1
                        Jzs[is][i][j][k] = 0.0; // ion species is species 1
                }
                // electric field
                Ex[i][j][k] =  0.0;
                Ey[i][j][k] =  0.0;
                Ez[i][j][k] =  0.0;
                // Magnetic field
                Bxn[i][j][k] = B0x*(-1.0+tanh(yBd)-tanh(yTd));
                Byn[i][j][k] = B0y;
                // add the initial X perturbation
                 xMdx = xM/deltax;
                 yBdy = yB/deltay;
                 yTdy = yT/deltay;
                 humpB = exp(-xMdx*xMdx-yBdy*yBdy);
                Bxn[i][j][k] -=(B0x*pertX)*humpB*(2.0*yBdy);
                Byn[i][j][k] +=(B0x*pertX)*humpB*(2.0*xMdx);

                // guide field
                Bzn[i][j][k] = sqrt(1e-10+ B0z *B0z + B0x*B0x - pow(Bxn[i][j][k], 2.0) ) ;



            }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
             xM = grid->getXC(i,j,k)- .5*Lx;
             yB = grid->getYC(i,j,k) - .25*Ly;
             yT = grid->getYC(i,j,k) - .75*Ly;
             yBd = yB/delta;
             yTd = yT/deltaT;
            for (int is = 0; is < ns; is++) {

                rhocs[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
              }
            Bxc[i][j][k] = B0x*(-1.0+tanh(yBd)-tanh(yTd));
            Byc[i][j][k] = B0y;
            // add the initial X perturbation
            xMdx = xM/deltax;
            yBdy = yB/deltay;
            yTdy = yT/deltay;
            humpB = exp(-xMdx*xMdx-yBdy*yBdy);
            Bxc[i][j][k] -=(B0x*pertX)*humpB*(2.0*yBdy);
            Byc[i][j][k] +=(B0x*pertX)*humpB*(2.0*xMdx);

            // guide field
            Bzc[i][j][k] = sqrt(1e-10+ B0z *B0z + B0x*B0x - pow(Bxc[i][j][k], 2.0) ) ;
        }

     CurrentFromAmpere(vct, col, grid);



} else {
  init(vct, grid, col);  // use the fields from restart file
}
    eq(Ex_rs, Ex, nxn, nyn, nzn);
    eq(Ey_rs, Ey, nxn, nyn, nzn);
    eq(Ez_rs, Ez, nxn, nyn, nzn);

    eq(Bx_rs, Bxn, nxn, nyn, nzn);
    eq(By_rs, Byn, nxn, nyn, nzn);
    eq(Bz_rs, Bzn, nxn, nyn, nzn);

    eq(Bxc_rs, Bxc, nxc, nyc, nzc);
    eq(Byc_rs, Byc, nxc, nyc, nzc);
    eq(Bzc_rs, Bzc, nxc, nyc, nzc);

    eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
    eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
      eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
      eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
      eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);
      eq(pXXsn_rs, rhons, nxn, nyn, nzn, ns);
      eq(pYYsn_rs, rhons, nxn, nyn, nzn, ns);
      eq(pZZsn_rs, rhons, nxn, nyn, nzn, ns);
    for (int is = 0; is < ns; is++) {
      //grid->interpN2C(rhocs_rs, is, rhons_rs);
      urms2 = pow(u0[is],2.0)+pow(uth[is],2.0);
      scale(pXXsn_rs, urms2, is, nxn, nyn, nzn);
      urms2 = pow(v0[is],2.0)+pow(vth[is],2.0);
      scale(pYYsn_rs, urms2, is, nxn, nyn, nzn);
      urms2 = pow(w0[is],2.0)+pow(wth[is],2.0);
      scale(pZZsn_rs, urms2, is, nxn, nyn, nzn);
    }

    SetLambda_Harris(grid, col);
    SetLambdaC_Harris(grid, col);
}


//Flux Rope based on pressure equilibrium
void EMfields3D::initFluxRope(VirtualTopology3D *vct, Grid *grid, Collective *col)
{
double xctr, yctr, r, teta, Bth;
  if (restart1 ==0) {
    if (vct->getCartesian_rank() ==0) {
      cout << "----------------------------------------" << endl;
      cout << "       Initialize 3D Flux Rope" << endl;
      cout << "----------------------------------------" << endl;
      cout << "B0x                              = " << B0x << endl;
      cout << "B0y                              = " << B0y << endl;
      cout << "B0z                              = " << B0z << endl;
      for (int i=0; i < ns; i++) {
        cout << "rho species " << i <<" = " << rhoINIT[i] << endl;
      }
      cout << "Smoothing Factor = " << Smooth << endl;
      cout << "-------------------------" << endl;
    }

    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++) {
			 xctr = Lx/2.0 + delta /10.0 * cos(grid->getZN(i,j,k)/Lz * 2.0*M_PI);
			 yctr = Lx/2.0 + delta /10.0 * sin(grid->getZN(i,j,k)/Lz * 2.0*M_PI);

			 r = sqrt(pow(grid->getXN(i,j,k)-xctr,2.0) + pow(grid->getYN(i,j,k)-yctr,2.0));
			 teta = atan2(grid->getYN(i,j,k)-yctr,grid->getXN(i,j,k)-xctr);

 /*         double r, teta;
          if (Cylindrical == 1) {
            //I think this is wrong it should be YN
            r = sqrt(pow(grid->getXN(i,j,k),2.0) + pow(grid->getZN(i,j,k),2.0));
            teta = 0;
          } else {
            r = sqrt(pow(grid->getXN(i,j,k)-Lx/2.0,2.0) + pow(grid->getYN(i,j,k)-Ly/2.0,2.0));
            teta = atan2(grid->getYN(i,j,k)-Ly/2.0,grid->getXN(i,j,k)-Lx/2.0);
          }
*/
           // initialize the density for species
           for (int is=0; is < ns; is++)
             rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] /FourPI * pow(delta,4.0) / pow(r*r + delta *delta, 2.0);

          // electric field
          Ex[i][j][k] =  0.0;
          Ey[i][j][k] =  0.0;
          Ez[i][j][k] =  0.0;
          // Magnetic field

          Bth = B0x * r * delta /(r*r+ delta*delta);
          if (Cylindrical == 1) {
            Bxn[i][j][k] = -Bth * sin(teta);
            Byn[i][j][k] = B0z;
            Bzn[i][j][k] = Bth * cos (teta);
          } else {
            Bxn[i][j][k] = -Bth * sin(teta);
            Byn[i][j][k] = Bth * cos (teta);
            Bzn[i][j][k] = B0z;
          }
          if (grid->getZN(i,j,k)<coilD) {
            Ex_ext[i][j][k] =  E0x_ext;
            Ey_ext[i][j][k] =  E0y_ext;
            Ez_ext[i][j][k] =  E0z_ext;
          }
            else {
              Ex_ext[i][j][k] =  0.0;
              Ey_ext[i][j][k] =  0.0;
              Ez_ext[i][j][k] =  0.0;
            }

          // external magnetic field
          Bx_ext[i][j][k] =  B0x_ext;
          By_ext[i][j][k] =  B0y_ext;
          Bz_ext[i][j][k] =  B0z_ext;
        }

    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          double r, teta;
          if (Cylindrical == 1) {
            r = sqrt(pow(grid->getXC(i,j,k),2.0) + pow(grid->getZC(i,j,k),2.0));
            teta = 0;
          } else {
            r = sqrt(pow(grid->getXC(i,j,k)-Lx/2.0,2.0) + pow(grid->getYC(i,j,k)-Ly/2.0,2.0));
            teta = atan2(grid->getYC(i,j,k)-Ly/2.0,grid->getXC(i,j,k)-Lx/2.0);
          }

          double Bth = B0x * r * delta /(r*r+ delta*delta);
          if (Cylindrical == 1) {
            Bxc[i][j][k] = -Bth * sin(teta);
            Byc[i][j][k] = B0z;
            Bzc[i][j][k] = Bth * cos (teta);
          } else {
            Bxc[i][j][k] = -Bth * sin(teta);
            Byc[i][j][k] = Bth * cos (teta);
            Bzc[i][j][k] = B0z;
          }

        }
       // communicate ghost
      communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
      communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
      communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


    // currents are used to calculate in the Maxwell's solver
    // The ion current is equal to 0 (all current is on electrons)
    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++) {
          Jxs[1][i][j][k] = 0.0; // ion species is species 1
          Jys[1][i][j][k] = 0.0; // ion species is species 1
          Jzs[1][i][j][k] = 0.0; // ion species is species 1
        }

    // calculate the electron current from
    eqValue(0.0,tempXN,nxn,nyn,nzn);
    eqValue(0.0,tempYN,nxn,nyn,nzn);
    eqValue(0.0,tempZN,nxn,nyn,nzn);
    grid->curlC2N(tempXN,tempYN,tempZN,Bxc,Byc,Bzc); // here you calculate curl(B)
    // all current is on electrons, calculated from Ampere's law
    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++) {  // electrons are species 0
          Jxs[0][i][j][k] = c*tempXN[i][j][k]/FourPI; // ion species is species 1
          Jys[0][i][j][k] = c*tempYN[i][j][k]/FourPI; // ion species is species 1
          Jzs[0][i][j][k] = c*tempZN[i][j][k]/FourPI; // ion species is species 1
        }

    for (int is=0 ; is<ns; is++) grid->interpN2C(rhocs,is,rhons);
  } else {
      init(vct, grid, col);;  // use the fields from restart file
  }

  if (damping != 0) {
    double scale_decay = L_square/10.0;
    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++) {
          Lambda[i][j][k]  = 0.0;

          double r;
          if (Cylindrical == 1)
            r = sqrt(pow(grid->getXN(i,j,k),2.0) + pow(grid->getYN(i,j,k)-Ly/2.0,2.0));
          else
            r = sqrt(pow(grid->getXN(i,j,k)-Lx/2.0,2.0) + pow(grid->getYN(i,j,k)-Ly/2.0,2.0));
          if (r>L_square)
            Lambda[i][j][k]  = 1.0* tanh((r-L_square)/scale_decay);

          if (vct->getZleft_neighbor() == MPI_PROC_NULL) {
          if (grid->getZN(i,j,k)<scale_decay)
          Lambda[i][j][k]  = 1.0* tanh((scale_decay-grid->getZN(i,j,k))/scale_decay);
          }
          if (vct->getZright_neighbor() == MPI_PROC_NULL) {
          //if (Lz-grid->getZN(i,j,k)<scale_decay)
          //Lambda[i][j][k]  = 1.0* tanh((scale_decay-(Lz-grid->getZN(i,j,k)))/scale_decay);
          }
        }
  }

}

//Initializes Dipole
void EMfields3D::setDipoleLagrange(VirtualTopology3D *vct, Grid *grid, Collective *col) {

  double a=delta;
  double a2=a*a;
  double xc=col->getx_center();
  double yc=col->gety_center();
  double zc=col->getz_center();
  
  bool twodim = false;
  if ( nzn == 4) twodim = true;

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double blp[3];
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);

         double rx = x-xc;
         double ry = y-yc;
         double rz = z-zc;
         if (twodim) rz = 0.0;
         if (twodim) zc = 0.0;
  
         double tmpEx = 0.0;
         double tmpEy = 0.0;
         double tmpEz = 0.0;
         double tmpBx = 0.0;
         double tmpBy = 0.0;
         double tmpBz = 0.0;
         loopY(blp, x, y, z, a, xc, yc, zc, B1y);
         tmpBx += blp[0];
         tmpBy += blp[1];
         tmpBz += blp[2];

         double vx = u_bulk;
         double vy = v_bulk;
         double vz = w_bulk;

         double c = col->getC();
         double c2 = c*c;

         Bx_ext[i][j][k] = tmpBx - (vy*tmpEz - vz*tmpEy)/c2;
         By_ext[i][j][k] = tmpBy - (vz*tmpEx - vx*tmpEz)/c2;
         Bz_ext[i][j][k] = tmpBz - (vx*tmpEy - vy*tmpEx)/c2;
         Ex_ext[i][j][k] = tmpEx + (vy*tmpBz - vz*tmpBy);
         Ey_ext[i][j][k] = tmpEy + (vz*tmpBx - vx*tmpBz);
         Ez_ext[i][j][k] = tmpEz + (vx*tmpBy - vy*tmpBx);

       }
     }
   }

   communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
   communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
   communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
   grid->interpN2C(Bxc_ext,Bx_ext);
   grid->interpN2C(Byc_ext,By_ext);
   grid->interpN2C(Bzc_ext,Bz_ext);

   // if (vct->getCartesian_rank() == 0) cout << " Updating E_ext.." << endl;

   // // USE tempXC,tempYC,tempZC to save v x Bd
   // for (int i=0; i<nxc-0; i++)
   //   for (int j=0; j<nyc-0; j++) 
   //     for (int k=0; k<nzc-0; k++) {
   //       double vxB[3];
   //       cross_product(u_bulk,v_bulk,w_bulk,Bxc_ext[i][j][k],Byc_ext[i][j][k],Bzc_ext[i][j][k],vxB);
   //       tempXC[i][j][k] = vxB[0];
   //       tempYC[i][j][k] = vxB[1];
   //       tempZC[i][j][k] = vxB[2];
   //     }

   // // Calculate the curl (v x Bd)
   // communicateCenterBC(nxc, nyc, nzc, tempXC, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
   // communicateCenterBC(nxc, nyc, nzc, tempYC, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
   // communicateCenterBC(nxc, nyc, nzc, tempZC, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
   // if (Cylindrical)
   //   grid->curlC2N_cyl(temp3X, temp3Y, temp3Z, tempXC, tempYC, tempZC);
   // else
   //   grid->curlC2N(temp3X, temp3Y, temp3Z, tempXC, tempYC, tempZC);

   // for (int i=0; i<nxn-0; i++)
   //   for (int j=0; j<nyn-0; j++) 
   //     for (int k=0; k<nzn-0; k++) {
   //       double dtvxT[3];
   //       cross_product(dt*u_bulk,dt*v_bulk,dt*w_bulk,temp3X[i][j][k],temp3Y[i][j][k],temp3Z[i][j][k],dtvxT);
   //       Ex_ext[i][j][k] += dtvxT[0];
   //       Ey_ext[i][j][k] += dtvxT[1];
   //       Ez_ext[i][j][k] += dtvxT[2];
   //     }

}

//Initializes Dipole
void EMfields3D::initDipole(VirtualTopology3D *vct, Grid *grid, Collective *col) {

  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize dipole" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B1x                              = " << B1x << endl;
    cout << "B1y                              = " << B1y << endl;
    cout << "B1z                              = " << B1z << endl;
  }
  Fext = 1;
  double distance;

  SetLambda(grid, col);

  double ebc[3];
  cross_product(ue0,ve0,we0,B0x,B0y,B0z,ebc);
  scale(ebc,-1.0,3);
  
  double L2=L_square*L_square;
  double a=delta;
  double a2=a*a;
  double xc=x_center;
  double yc=y_center;
  double zc=z_center;
  
  bool twodim = false;
  if ( nzn == 4) twodim = true;

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);

         Bxn[i][j][k] = Fzro*B0x;//*x/Lx;
         Byn[i][j][k] = Fzro*B0y;//*x/Lx;
         Bzn[i][j][k] = Fzro*B0z;//*x/Lx;
         Ex [i][j][k] = Fzro*ebc[0];
         Ey [i][j][k] = Fzro*ebc[1];
         Ez [i][j][k] = Fzro*ebc[2];

         double xc=x_center;
         double yc=y_center;
         double zc=z_center;
  
         double rx = x-xc;
         double ry = y-yc;
         double rz = z-zc;
         if (twodim) rz = 0.0;
         if (twodim) zc = 0.0;

         Ex_ext[i][j][k] = 0.0;
         Ey_ext[i][j][k] = 0.0;
         Ez_ext[i][j][k] = 0.0;
         Bx_ext[i][j][k] = 0.0;
         By_ext[i][j][k] = 0.0;
         Bz_ext[i][j][k] = 0.0;
         double blp[3];
         loopY(blp, x, y, z, a, xc, yc, zc, B1y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
  
         double r2 = rx*rx + ry*ry + rz*rz;

         if (r2 < L2) {
           Bxn[i][j][k] = 0.0; //TEST
           Byn[i][j][k] = 0.0; //TEST
           Bzn[i][j][k] = 0.0; //TEST
           Ex [i][j][k] = 0.0; //TEST
           Ey [i][j][k] = 0.0; //TEST
           Ez [i][j][k] = 0.0; //TEST
         }

         for (int is=0; is < ns; is++) {
     double rhof;
     rhof = r2 < 10*L2 ? r2/(10*L2) : 1.0;
           rhons[is][i][j][k] = rhof * rhoINIT[is] / FourPI;
         }

      }
    }
  }

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);

  communicateNodeBC(nxn, nyn, nzn, Bxn, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Byn, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bzn, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc,Bxn);
  grid->interpN2C(Byc,Byn);
  grid->interpN2C(Bzc,Bzn);

}

void EMfields3D::shiftFields(VirtualTopology3D *vct, int xdir,int ydir,int zdir) {

  int    ibeg;
  int    iend;
  double vx    = u_bulk;
  double vy    = v_bulk;
  double vz    = w_bulk;
  double Bxbc  = Fzro*B0x;
  double Bybc  = Fzro*B0y;
  double Bzbc  = Fzro*B0z;
  double Exbc  = w_bulk*Fzro*B0y - v_bulk*Fzro*B0z;
  double Eybc  = u_bulk*Fzro*B0z - w_bulk*Fzro*B0x;
  double Ezbc  = v_bulk*Fzro*B0x - u_bulk*Fzro*B0y;
  double c2    = c*c;

  double tmpEx = Exbc - (vy*Bzbc - vz*Bybc);
  double tmpEy = Eybc - (vz*Bxbc - vx*Bzbc);
  double tmpEz = Ezbc - (vx*Bybc - vy*Bxbc);

  double tmpBx = Bxbc - (vy*Ezbc - vz*Eybc)/c2;
  double tmpBy = Bybc - (vz*Exbc - vx*Ezbc)/c2;
  double tmpBz = Bzbc - (vx*Eybc - vy*Exbc)/c2;

  if (vct->getCartesian_rank() == 0) {
    std::cout << " Shifting field in:  " << std::endl;
    std::cout << "              xdir = " << xdir << std::endl;
    std::cout << "              ydir = " << ydir << std::endl;
    std::cout << "              zdir = " << zdir << std::endl;
  }

  MPI_Barrier(MPI_COMM_WORLD);

  /* --------------------- */
  /* Shift the node fields */
  /* --------------------- */

  // Shift left (xdir=-1)
  if (xdir==-1) {
    for (int i=1; i < nxn; i++) {
      for (int j=0; j < nyn; j++) {
        for (int k=0; k < nzn; k++) {
          Exth[i-1][j][k] = Exth[i][j][k];
          Eyth[i-1][j][k] = Eyth[i][j][k];
          Ezth[i-1][j][k] = Ezth[i][j][k];
          Ex  [i-1][j][k] = Ex  [i][j][k];
          Ey  [i-1][j][k] = Ey  [i][j][k];
          Ez  [i-1][j][k] = Ez  [i][j][k];
          Bxn [i-1][j][k] = Bxn [i][j][k];
          Byn [i-1][j][k] = Byn [i][j][k];
          Bzn [i-1][j][k] = Bzn [i][j][k];

          Bx_ext[i-1][j][k] = Bx_ext[i][j][k];
          By_ext[i-1][j][k] = By_ext[i][j][k];
          Bz_ext[i-1][j][k] = Bz_ext[i][j][k];
          Ex_ext[i-1][j][k] = Ex_ext[i][j][k];
          Ey_ext[i-1][j][k] = Ey_ext[i][j][k];
          Ez_ext[i-1][j][k] = Ez_ext[i][j][k];
        }
      }
    }
  }
  // Shift right (xdir= 1)
  if (xdir== 1) {
    for (int i=nxn-2; i >= 0; i--) {
      for (int j=0; j < nyn; j++) {
        for (int k=0; k < nzn; k++) {
          Exth[i+1][j][k] = Exth[i][j][k];
          Eyth[i+1][j][k] = Eyth[i][j][k];
          Ezth[i+1][j][k] = Ezth[i][j][k];
          Ex  [i+1][j][k] = Ex  [i][j][k];
          Ey  [i+1][j][k] = Ey  [i][j][k];
          Ez  [i+1][j][k] = Ez  [i][j][k];
          Bxn [i+1][j][k] = Bxn [i][j][k];
          Byn [i+1][j][k] = Byn [i][j][k];
          Bzn [i+1][j][k] = Bzn [i][j][k];

          Bx_ext[i+1][j][k] = Bx_ext[i][j][k];
          By_ext[i+1][j][k] = By_ext[i][j][k];
          Bz_ext[i+1][j][k] = Bz_ext[i][j][k];
          Ex_ext[i+1][j][k] = Ex_ext[i][j][k];
          Ey_ext[i+1][j][k] = Ey_ext[i][j][k];
          Ez_ext[i+1][j][k] = Ez_ext[i][j][k];
        }
      }
    }
  }

  /* ------------------------------ */
  /* Insert the incoming field (BC) */
  /* ------------------------------ */
  if (xdir== 1) {       // In X left
    if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
      int i = 0;
      for (int j=0; j < nyn; j++) {
        for (int k=0; k < nzn; k++) {
          Exth[i][j][k] = tmpEx;
          Eyth[i][j][k] = tmpEy;
          Ezth[i][j][k] = tmpEz;
          Ex  [i][j][k] = tmpEx;
          Ey  [i][j][k] = tmpEy;
          Ez  [i][j][k] = tmpEz;
          Bxn [i][j][k] = tmpBx;
          Byn [i][j][k] = tmpBy;
          Bzn [i][j][k] = tmpBz;

          Bx_ext[i][j][k] = 0.0;
          By_ext[i][j][k] = 0.0;
          Bz_ext[i][j][k] = 0.0;
          Ex_ext[i][j][k] = 0.0;
          Ey_ext[i][j][k] = 0.0;
          Ez_ext[i][j][k] = 0.0;
        }
      }
    }
  }
  if (xdir==-1) {       // In X right
    if (vct->getXright_neighbor() == MPI_PROC_NULL) {
      int i = nxn-1;
      for (int j=0; j < nyn; j++) {
        for (int k=0; k < nzn; k++) {
          Exth[i][j][k] = tmpEx;
          Eyth[i][j][k] = tmpEy;
          Ezth[i][j][k] = tmpEz;
          Ex  [i][j][k] = tmpEx;
          Ey  [i][j][k] = tmpEy;
          Ez  [i][j][k] = tmpEz;
          Bxn [i][j][k] = tmpBx;
          Byn [i][j][k] = tmpBy;
          Bzn [i][j][k] = tmpBz;

          Bx_ext[i][j][k] = 0.0;
          By_ext[i][j][k] = 0.0;
          Bz_ext[i][j][k] = 0.0;
          Ex_ext[i][j][k] = 0.0;
          Ey_ext[i][j][k] = 0.0;
          Ez_ext[i][j][k] = 0.0;
        }
      }
    }
  }
  
  /* ------------------------ */
  /* Shift the magnetic field */
  /* ------------------------ */

  // Shift left (xdir=-1)
  if (xdir==-1) {
    for (int i=1; i < nxc; i++) {
      for (int j=0; j < nyc; j++) {
        for (int k=0; k < nzc; k++) {
          Bxc[i-1][j][k] = Bxc[i][j][k];
          Byc[i-1][j][k] = Byc[i][j][k];
          Bzc[i-1][j][k] = Bzc[i][j][k];
        }
      }
    }
  }
  // Shift left (xdir= 1)
  if (xdir== 1) {
    for (int i=nxc-2; i >= 0; i--) {
      for (int j=0; j < nyc; j++) {
        for (int k=0; k < nzc; k++) {
          Bxc[i+1][j][k] = Bxc[i][j][k];
          Byc[i+1][j][k] = Byc[i][j][k];
          Bzc[i+1][j][k] = Bzc[i][j][k];
        }
      }
    }
  }

  /* ------------------------------ */
  /* Insert the incoming field (BC) */
  /* ------------------------------ */
  if (xdir== 1) {       // In X left
    if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
      int i = 0;
      for (int j=0; j < nyc; j++) {
        for (int k=0; k < nzc; k++) {
          Bxc[i][j][k] = tmpBx;
          Byc[i][j][k] = tmpBy;
          Bzc[i][j][k] = tmpBz;
        }
      }
    }
  }
  if (xdir==-1) {       // In X right
    if (vct->getXright_neighbor() == MPI_PROC_NULL) {
      int i = nxc-1;
      for (int j=0; j < nyc; j++) {
        for (int k=0; k < nzc; k++) {
          Bxc[i][j][k] = tmpBx;
          Byc[i][j][k] = tmpBy;
          Bzc[i][j][k] = tmpBz;
        }
      }
    }
  }
  
}

void EMfields3D::initHalfPlanet(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  if (vct->getCartesian_rank() == 0) {
    cout << "------------------------------------------" << endl;
    cout << "Initialize half planet" << endl;
    cout << "------------------------------------------" << endl;
    cout << "B1x                              = " << B1x << endl;
    cout << "B1y                              = " << B1y << endl;
    cout << "B1z                              = " << B1z << endl;
  }
  Fext = 1;
  double distance;

  double ebc[3];
  cross_product(ue0,ve0,we0,B0x,B0y,B0z,ebc);
  scale(ebc,-1.0,3);

  double a=0.75*L_square;
  double xc=Lx;
  double yc=y_center;
  double zc=z_center;
  
   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
         }
         //Ex[i][j][k] = ebc[0];
         //Ey[i][j][k] = ebc[1];
         //Ez[i][j][k] = ebc[2];
         double blp[3];
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);

         loopY(blp, x, y, z, a, xc, yc, zc, -B1y);
         Bx_ext[i][j][k] = blp[0];
         By_ext[i][j][k] = blp[1];
         Bz_ext[i][j][k] = blp[2];

         Bxn[i][j][k] = B0x;
         Byn[i][j][k] = B0y;
         Bzn[i][j][k] = B0z;
      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);

  // initialize B on centers
  for (int i=0; i < nxc; i++) {
    for (int j=0; j < nyc; j++) {
      for (int k=0; k < nzc; k++) {
        Bxc[i][j][k] = B0x;
        Byc[i][j][k] = B0y;
        Bzc[i][j][k] = B0z;
      }
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);
  //fclose(Blog);

  for (int is=0 ; is<ns; is++)
    grid->interpN2C(rhocs,is,rhons);

  if (restart1 ==0) {
    //  do nothing
  } else { // EM initialization from RESTART
    init(vct,grid,col);  // use the fields from restart file
  }
}

#define MODE_A

/*! initiliaze EM for Bessel test */
void EMfields3D::initBessel1D(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize Bessel function 1D            " << endl;
      cout << "------------------------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          // electric field
          double x = grid->getXN(i,j,k);
          double y = grid->getYN(i,j,k);
#ifdef MODE_A
          Ex[i][j][k] = 0;
          Ey[i][j][k] = 0;
          Ez[i][j][k] = -besselJ(1, x*ZERO_J1/Lx); //besselJ(1, x*ZERO_J1/Lx);
          // Magnetic field
          Bxn[i][j][k] = 0;
          Byn[i][j][k] = 0;
          Bzn[i][j][k] = 0;
#else

          Ex[i][j][k] = 0;
          Ey[i][j][k] = 0;
          Ez[i][j][k] = 0;
          // Magnetic field
          Bxn[i][j][k] = 0;
          Byn[i][j][k] = 0;
          Bzn[i][j][k] = -besselJ(1, x*ZERO_J0/Lx); 
#endif
        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          double x = grid->getXC(i,j,k);
          double y = grid->getYC(i,j,k);
#ifdef MODE_A
          Bxc[i][j][k] = 0;
          Byc[i][j][k] = 0;
          Bzc[i][j][k] = 0;
#else
          // Magnetic field
          Bxc[i][j][k] = 0;
          Byc[i][j][k] = 0;
          Bzc[i][j][k] = -besselJ(1, x*ZERO_J0/Lx);
#endif
        }
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

void EMfields3D::initBessel2D(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize Bessel function 2D            " << endl;
      cout << "------------------------------------------" << endl;
    }
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          // electric field
          double x = grid->getXN(i,j,k);
          double y = grid->getYN(i,j,k);
          double omega = sqrt((ZERO_J0/Lx)*(ZERO_J1/Lx) + (2*M_PI/Ly)*(2*M_PI/Ly));
          double kz = 2*M_PI/Ly;
          Ex[i][j][k] = 0;
          Ey[i][j][k] = 0;
          Ez[i][j][k] = -sin(y*2*M_PI/Ly)*besselJ(1, x*ZERO_J1/Lx); 
          // Magnetic field
          Bxn[i][j][k] = 0;
          Byn[i][j][k] = 0;
          Bzn[i][j][k] = 0;
        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          // Magnetic field
          double x = grid->getXC(i,j,k);
          double y = grid->getYC(i,j,k);
          double kz = 2*M_PI/Ly;
          Bxc[i][j][k] = 0;
          Byc[i][j][k] = 0;
          Bzc[i][j][k] = 0;
        }
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

void EMfields3D::initTEmode(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize TE mode                       " << endl;
      cout << "------------------------------------------" << endl;
    }

    double Kz = 2*M_PI/Ly;
    double Kr = ZERO_J1/Lx;
    double omega = sqrt(Kz*Kz + Kr*Kr);

    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          // electric field
          double x = grid->getXN(i,j,k);
          double y = grid->getYN(i,j,k);
          double E_theta = -(omega/Kr)*besselJ(1, x*Kr)*sin(y*Kz);
          double B_r     =  (Kz/Kr)*besselJ(1, x*Kr)*sin(y*Kz);
          double B_z     =  besselJ(0, x*Kr)*cos(y*Kz);
          Ex[i][j][k] = 0;
          Ey[i][j][k] = 0;
          Ez[i][j][k] = -E_theta;
          // Magnetic field
          Bxn[i][j][k] = B_r;
          Byn[i][j][k] = B_z;
          Bzn[i][j][k] = 0;
        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          // Magnetic field
          double x = grid->getXC(i,j,k);
          double y = grid->getYC(i,j,k);
          double B_r     =  (Kz/Kr)*besselJ(1, x*Kr)*sin(y*Kz);
          double B_z     =  besselJ(0, x*Kr)*cos(y*Kz);
          Bxc[i][j][k] = B_r;
          Byc[i][j][k] = B_z;
          Bzc[i][j][k] = 0;
        }
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}

void EMfields3D::initTMmode(VirtualTopology3D * vct, Grid * grid, Collective *col) {
  // perturbation localized in X
  if (restart1 == 0) {
    // initialize
    if (vct->getCartesian_rank() == 0) {
      cout << "------------------------------------------" << endl;
      cout << "Initialize TM mode                       " << endl;
      cout << "------------------------------------------" << endl;
    }
    double Kz = 2*M_PI/Ly;
    double Kr = ZERO_J0/Lx;
    double omega = sqrt(Kz*Kz + Kr*Kr);

    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          // initialize the density for species
          for (int is = 0; is < ns; is++) {
              rhons[is][i][j][k] = qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
          }
          // electric field
          double x = grid->getXN(i,j,k);
          double y = grid->getYN(i,j,k);
          double E_r = Kz*besselJ(1, x*Kr)*sin(Kz*y);
          double E_z = besselJ(0, x*Kr)*cos(Kz*y);
          double B_theta = omega*besselJ(1, x*Kr)*sin(Kz*y);
          Ex[i][j][k] = E_r;
          Ey[i][j][k] = E_z;
          Ez[i][j][k] = 0;
          // Magnetic field
          Bxn[i][j][k] = 0;
          Byn[i][j][k] = 0;
          Bzn[i][j][k] = -B_theta;
        }
    // initialize B on centers
    for (int i = 0; i < nxc; i++)
      for (int j = 0; j < nyc; j++)
        for (int k = 0; k < nzc; k++) {
          // Magnetic field
          double x = grid->getXC(i,j,k);
          double y = grid->getYC(i,j,k);
          double B_theta = omega*besselJ(1, x*Kr)*sin(Kz*y);
          Bxc[i][j][k] = 0;
          Byc[i][j][k] = 0;
          Bzc[i][j][k] = -B_theta;
        }
    for (int is = 0; is < ns; is++)
      grid->interpN2C(rhocs, is, rhons);
  }
  else {
    init(vct, grid, col);            // use the fields from restart file
  }
}


void EMfields3D::initPulse(VirtualTopology3D * vct, Grid * grid, Collective *col) {
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++)
        for (int k = 0; k < nzn; k++) {
          double x = grid->getXN(i,j,k);
          double y = grid->getYN(i,j,k);
          double z = grid->getZN(i,j,k);
          double xl = x-x_center;
          double yl = y-y_center;
          double zl = z-z_center;
          double r = sqrt(xl*xl + yl*yl + zl*zl);
          if (r < L_square) Ez[i][j][k] = 1.0;

    }

}


/*! Calculate the susceptibility on the boundary leftX */
void EMfields3D::sustensorLeftX(double **susxx, double **susyx, double **suszx) {
  double beta, omcx, omcy, omcz, denom;
  for (int j = 0; j < nyn; j++)
    for (int k = 0; k < nzn; k++) {
      susxx[j][k] = 1.0;
      susyx[j][k] = 0.0;
      suszx[j][k] = 0.0;
    }
  for (int is = 0; is < ns; is++) {
    beta = .5 * qom[is] * dt / c;
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++) {
        omcx = beta * (Bxn[1][j][k] + Fext*Bx_ext[1][j][k]);
        omcy = beta * (Byn[1][j][k] + Fext*By_ext[1][j][k]);
        omcz = beta * (Bzn[1][j][k] + Fext*Bz_ext[1][j][k]);
        denom = FourPI / 2 * delt * dt / c * qom[is] * rhons[is][1][j][k] / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
        susxx[j][k] += (  1.0 + omcx * omcx) * denom;
        susyx[j][k] += (-omcz + omcx * omcy) * denom;
        suszx[j][k] += ( omcy + omcx * omcz) * denom;
      }
  }

}
/*! Calculate the susceptibility on the boundary rightX */
void EMfields3D::sustensorRightX(double **susxx, double **susyx, double **suszx) {
  double beta, omcx, omcy, omcz, denom;
  for (int j = 0; j < nyn; j++)
    for (int k = 0; k < nzn; k++) {
      susxx[j][k] = 1.0;
      susyx[j][k] = 0.0;
      suszx[j][k] = 0.0;
    }
  for (int is = 0; is < ns; is++) {
    beta = .5 * qom[is] * dt / c;
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++) {
        omcx = beta * (Bxn[nxn - 2][j][k] + Fext*Bx_ext[nxn - 2][j][k]);
        omcy = beta * (Byn[nxn - 2][j][k] + Fext*By_ext[nxn - 2][j][k]);
        omcz = beta * (Bzn[nxn - 2][j][k] + Fext*Bz_ext[nxn - 2][j][k]);
        denom = FourPI / 2 * delt * dt / c * qom[is] * rhons[is][nxn - 2][j][k] / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
        susxx[j][k] += (  1.0 + omcx * omcx) * denom;
        susyx[j][k] += (-omcz + omcx * omcy) * denom;
        suszx[j][k] += ( omcy + omcx * omcz) * denom;
      }
  }
}

/*! Calculate the susceptibility on the boundary left */
void EMfields3D::sustensorLeftY(double **susxy, double **susyy, double **suszy) {
  double beta, omcx, omcy, omcz, denom;
  for (int i = 0; i < nxn; i++)
    for (int k = 0; k < nzn; k++) {
      susxy[i][k] = 0.0;
      susyy[i][k] = 1.0;
      suszy[i][k] = 0.0;
    }
  for (int is = 0; is < ns; is++) {
    beta = .5 * qom[is] * dt / c;
    for (int i = 0; i < nxn; i++)
      for (int k = 0; k < nzn; k++) {
        omcx = beta * (Bxn[i][1][k] + Fext*Bx_ext[i][1][k]);
        omcy = beta * (Byn[i][1][k] + Fext*By_ext[i][1][k]);
        omcz = beta * (Bzn[i][1][k] + Fext*Bz_ext[i][1][k]);
        denom = FourPI / 2 * delt * dt / c * qom[is] * rhons[is][i][1][k] / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
        susxy[i][k] += ( omcz + omcx * omcy) * denom;
        susyy[i][k] += (  1.0 + omcy * omcy) * denom;
        suszy[i][k] += (-omcx + omcy * omcz) * denom;
      }
  }

}
/*! Calculate the susceptibility on the boundary right */
void EMfields3D::sustensorRightY(double **susxy, double **susyy, double **suszy) {
  double beta, omcx, omcy, omcz, denom;
  for (int i = 0; i < nxn; i++)
    for (int k = 0; k < nzn; k++) {
      susxy[i][k] = 0.0;
      susyy[i][k] = 1.0;
      suszy[i][k] = 0.0;
    }
  for (int is = 0; is < ns; is++) {
    beta = .5 * qom[is] * dt / c;
    for (int i = 0; i < nxn; i++)
      for (int k = 0; k < nzn; k++) {
        omcx = beta * (Bxn[i][nyn - 2][k] + Fext*Bx_ext[i][nyn - 2][k]);
        omcy = beta * (Byn[i][nyn - 2][k] + Fext*By_ext[i][nyn - 2][k]);
        omcz = beta * (Bzn[i][nyn - 2][k] + Fext*Bz_ext[i][nyn - 2][k]);
        denom = FourPI / 2 * delt * dt / c * qom[is] * rhons[is][i][nyn - 2][k] / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
        susxy[i][k] += ( omcz + omcx * omcy) * denom;
        susyy[i][k] += (  1.0 + omcy * omcy) * denom;
        suszy[i][k] += (-omcx + omcy * omcz) * denom;
      }
  }
}

/*! Calculate the susceptibility on the boundary left */
void EMfields3D::sustensorLeftZ(double **susxz, double **susyz, double **suszz) {
  double beta, omcx, omcy, omcz, denom;
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++) {
      susxz[i][j] = 0.0;
      susyz[i][j] = 0.0;
      suszz[i][j] = 1.0;
    }
  for (int is = 0; is < ns; is++) {
    beta = .5 * qom[is] * dt / c;
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++) {
        omcx = beta * (Bxn[i][j][1] + Fext*Bx_ext[i][j][1]);
        omcy = beta * (Byn[i][j][1] + Fext*By_ext[i][j][1]);
        omcz = beta * (Bzn[i][j][1] + Fext*Bz_ext[i][j][1]);
        denom = FourPI / 2 * delt * dt / c * qom[is] * rhons[is][i][j][1] / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
        susxz[i][j] += (-omcy + omcx * omcz) * denom;
        susyz[i][j] += ( omcx + omcy * omcz) * denom;
        suszz[i][j] += (  1.0 + omcz * omcz) * denom;
      }
  }

}
/*! Calculate the susceptibility on the boundary right */
void EMfields3D::sustensorRightZ(double **susxz, double **susyz, double **suszz) {
  double beta, omcx, omcy, omcz, denom;
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++) {
      susxz[i][j] = 0.0;
      susyz[i][j] = 0.0;
      suszz[i][j] = 1.0;
    }
  for (int is = 0; is < ns; is++) {
    beta = .5 * qom[is] * dt / c;
    for (int i = 0; i < nxn; i++)
      for (int j = 0; j < nyn; j++) {
        omcx = beta * (Bxn[i][j][nzn - 2] + Fext*Bx_ext[i][j][nzn - 2]);
        omcy = beta * (Byn[i][j][nzn - 2] + Fext*By_ext[i][j][nzn - 2]);
        omcz = beta * (Bzn[i][j][nzn - 2] + Fext*Bz_ext[i][j][nzn - 2]);
        denom = FourPI / 2 * delt * dt / c * qom[is] * rhons[is][i][j][nyn - 2] / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
        susxz[i][j] += (-omcy + omcx * omcz) * denom;
        susyz[i][j] += ( omcx + omcy * omcz) * denom;
        suszz[i][j] += (  1.0 + omcz * omcz) * denom;
      }
  }
}

/*! Perfect conductor boundary conditions: LEFT wall */
void EMfields3D::perfectConductorLeft(double ***imageX, double ***imageY, double ***imageZ, double ***vectorX, double ***vectorY, double ***vectorZ, int dir, Grid * grid) {
  double** susxy;
  double** susyy;
  double** suszy;
  double** susxx;
  double** susyx;
  double** suszx;
  double** susxz;
  double** susyz;
  double** suszz;
  switch(dir) {
    case 0:  // boundary condition on X-DIRECTION 
      susxx = newArr2(double,nyn,nzn);
      susyx = newArr2(double,nyn,nzn);
      suszx = newArr2(double,nyn,nzn);
      sustensorLeftX(susxx, susyx, suszx);
      for (int i=1; i <  nyn-1;i++)
        for (int j=1; j <  nzn-1;j++) {
          imageX[1][i][j] = vectorX[1][i][j] - (Ex[1][i][j] - susyx[i][j]*vectorY[1][i][j] - suszx[i][j]*vectorZ[1][i][j] - Jxh[1][i][j]*dt*th*FourPI)/susxx[i][j];
          imageY[1][i][j] = vectorY[1][i][j] - 0.0*vectorY[2][i][j];
          imageZ[1][i][j] = vectorZ[1][i][j] - 0.0*vectorZ[2][i][j];
        }
      delArr2(susxx,nxn);
      delArr2(susyx,nxn);
      delArr2(suszx,nxn);
      break;
    case 1: // boundary condition on Y-DIRECTION
      susxy = newArr2(double,nxn,nzn);
      susyy = newArr2(double,nxn,nzn);
      suszy = newArr2(double,nxn,nzn);
      sustensorLeftY(susxy, susyy, suszy);
      for (int i=1; i < nxn-1;i++)
        for (int j=1; j <  nzn-1;j++) {
          imageX[i][1][j] = vectorX[i][1][j] - 0.0*vectorX[i][2][j];
          imageY[i][1][j] = vectorY[i][1][j] - (Ey[i][1][j] - susxy[i][j]*vectorX[i][1][j] - suszy[i][j]*vectorZ[i][1][j] - Jyh[i][1][j]*dt*th*FourPI)/susyy[i][j];
          imageZ[i][1][j] = vectorZ[i][1][j] - 0.0*vectorZ[i][2][j];
        }
      delArr2(susxy,nxn);
      delArr2(susyy,nxn);
      delArr2(suszy,nxn);
      break;
    case 2: // boundary condition on Z-DIRECTION
      susxz = newArr2(double,nxn,nyn);
      susyz = newArr2(double,nxn,nyn);
      suszz = newArr2(double,nxn,nyn);
      sustensorLeftZ(susxz, susyz, suszz);
      for (int i=1; i <  nxn-1;i++)
        for (int j=1; j <  nyn-1;j++) {
          imageX[i][j][1] = vectorX[i][j][1];
          imageY[i][j][1] = vectorX[i][j][1];
          imageZ[i][j][1] = vectorZ[i][j][1] - (Ez[i][j][1] - susxz[i][j]*vectorX[i][j][1] - susyz[i][j]*vectorY[i][j][1] - Jzh[i][j][1]*dt*th*FourPI)/suszz[i][j];
        }
      delArr2(susxz,nxn);
      delArr2(susyz,nxn);
      delArr2(suszz,nxn);
      break;
  }
}

/*! Perfect conductor boundary conditions: RIGHT wall */
void EMfields3D::perfectConductorRight(double ***imageX, double ***imageY, double ***imageZ, double ***vectorX, double ***vectorY, double ***vectorZ, int dir, Grid * grid) {
  double beta, omcx, omcy, omcz, denom;
  double** susxy;
  double** susyy;
  double** suszy;
  double** susxx;
  double** susyx;
  double** suszx;
  double** susxz;
  double** susyz;
  double** suszz;
  switch(dir) {
    case 0: // boundary condition on X-DIRECTION RIGHT
      susxx = newArr2(double,nyn,nzn);
      susyx = newArr2(double,nyn,nzn);
      suszx = newArr2(double,nyn,nzn);
      sustensorRightX(susxx, susyx, suszx);
      for (int i=1; i < nyn-1;i++)
        for (int j=1; j <  nzn-1;j++) {
          imageX[nxn-2][i][j] = vectorX[nxn-2][i][j] - (Ex[nxn-2][i][j] - susyx[i][j]*vectorY[nxn-2][i][j] - suszx[i][j]*vectorZ[nxn-2][i][j] - Jxh[nxn-2][i][j]*dt*th*FourPI)/susxx[i][j];
          imageY[nxn-2][i][j] = vectorY[nxn-2][i][j] - 0.0 * vectorY[nxn-3][i][j];
          imageZ[nxn-2][i][j] = vectorZ[nxn-2][i][j] - 0.0 * vectorZ[nxn-3][i][j];
        }
      delArr2(susxx,nxn);
      delArr2(susyx,nxn);       
      delArr2(suszx,nxn);
      break;
    case 1: // boundary condition on Y-DIRECTION RIGHT
      susxy = newArr2(double,nxn,nzn);
      susyy = newArr2(double,nxn,nzn);
      suszy = newArr2(double,nxn,nzn);
      sustensorRightY(susxy, susyy, suszy);
      for (int i=1; i < nxn-1;i++)
        for (int j=1; j < nzn-1;j++) {
          imageX[i][nyn-2][j] = vectorX[i][nyn-2][j] - 0.0*vectorX[i][nyn-3][j];
          imageY[i][nyn-2][j] = vectorY[i][nyn-2][j] - (Ey[i][nyn-2][j] - susxy[i][j]*vectorX[i][nyn-2][j] - suszy[i][j]*vectorZ[i][nyn-2][j] - Jyh[i][nyn-2][j]*dt*th*FourPI)/susyy[i][j];
          imageZ[i][nyn-2][j] = vectorZ[i][nyn-2][j] - 0.0*vectorZ[i][nyn-3][j];
        }
      delArr2(susxy,nxn);
      delArr2(susyy,nxn);
      delArr2(suszy,nxn);
      break;
    case 2: // boundary condition on Z-DIRECTION RIGHT
      susxz = newArr2(double,nxn,nyn);
      susyz = newArr2(double,nxn,nyn);
      suszz = newArr2(double,nxn,nyn);
      sustensorRightZ(susxz, susyz, suszz);
      for (int i=1; i < nxn-1;i++)
        for (int j=1; j < nyn-1;j++) {
          imageX[i][j][nzn-2] = vectorX[i][j][nzn-2];
          imageY[i][j][nzn-2] = vectorY[i][j][nzn-2];
          imageZ[i][j][nzn-2] = vectorZ[i][j][nzn-2] - (Ez[i][j][nzn-2] - susxz[i][j]*vectorX[i][j][nzn-2] - susyz[i][j]*vectorY[i][j][nzn-2] - Jzh[i][j][nzn-2]*dt*th*FourPI)/suszz[i][j];
        }
      delArr2(susxz,nxn);
      delArr2(susyz,nxn);       
      delArr2(suszz,nxn);
      break;
  }
}

/*! Perfect conductor boundary conditions for source: LEFT WALL */
void EMfields3D::perfectConductorLeftS(double ***vectorX, double ***vectorY, double ***vectorZ, int dir) {

  double ebc[3];

  // Assuming E = - ve x B
  cross_product(ue0,ve0,we0,B0x,B0y,B0z,ebc);
  scale(ebc,-1.0*Fzro,3);

  switch(dir) {
    case 0: // boundary condition on X-DIRECTION LEFT
      for (int i=1; i < nyn-1;i++)
        for (int j=1; j < nzn-1;j++) {
          vectorX[1][i][j] = 0.0;
          vectorY[1][i][j] = ebc[1];
          vectorZ[1][i][j] = ebc[2];
          //+//          vectorX[1][i][j] = 0.0;
          //+//          vectorY[1][i][j] = 0.0;
          //+//          vectorZ[1][i][j] = 0.0;
        }
      break;
    case 1: // boundary condition on Y-DIRECTION LEFT
      for (int i=1; i < nxn-1;i++)
        for (int j=1; j < nzn-1;j++) {
          vectorX[i][1][j] = ebc[0];
          vectorY[i][1][j] = 0.0;
          vectorZ[i][1][j] = ebc[2];
          //+//          vectorX[i][1][j] = 0.0;
          //+//          vectorY[i][1][j] = 0.0;
          //+//          vectorZ[i][1][j] = 0.0;
        }
      break;
    case 2: // boundary condition on Z-DIRECTION LEFT
      for (int i=1; i < nxn-1;i++)
        for (int j=1; j <  nyn-1;j++) {
          vectorX[i][j][1] = ebc[0];
          vectorY[i][j][1] = ebc[1];
          vectorZ[i][j][1] = 0.0;
          //+//          vectorX[i][j][1] = 0.0;
          //+//          vectorY[i][j][1] = 0.0;
          //+//          vectorZ[i][j][1] = 0.0;
        }
      break;
  }
}

/*! Perfect conductor boundary conditions for source: RIGHT WALL */
void EMfields3D::perfectConductorRightS(double ***vectorX, double ***vectorY, double ***vectorZ, int dir) {

  double ebc[3];

  // Assuming E = - ve x B
  cross_product(ue0,ve0,we0,B0x,B0y,B0z,ebc);
  scale(ebc,-1.0*Fzro,3);

  switch(dir) {
    case 0: // boundary condition on X-DIRECTION RIGHT
      for (int i=1; i < nyn-1;i++)
        for (int j=1; j < nzn-1;j++) {
          vectorX[nxn-2][i][j] = 0.0;
          vectorY[nxn-2][i][j] = ebc[1];
          vectorZ[nxn-2][i][j] = ebc[2];
          //+//          vectorX[nxn-2][i][j] = 0.0;
          //+//          vectorY[nxn-2][i][j] = 0.0;
          //+//          vectorZ[nxn-2][i][j] = 0.0;
        }
      break;
    case 1: // boundary condition on Y-DIRECTION RIGHT
      for (int i=1; i < nxn-1;i++)
        for (int j=1; j < nzn-1;j++) {
          vectorX[i][nyn-2][j] = ebc[0];
          vectorY[i][nyn-2][j] = 0.0;
          vectorZ[i][nyn-2][j] = ebc[2];
          //+//          vectorX[i][nyn-2][j] = 0.0;
          //+//          vectorY[i][nyn-2][j] = 0.0;
          //+//          vectorZ[i][nyn-2][j] = 0.0;
        }
      break;
    case 2:
      for (int i=1; i <  nxn-1;i++)
        for (int j=1; j <  nyn-1;j++) {
          vectorX[i][j][nzn-2] = ebc[0];
          vectorY[i][j][nzn-2] = ebc[1];
          vectorZ[i][j][nzn-2] = 0.0;
          //+//          vectorX[i][j][nzn-2] = 0.0;
          //+//          vectorY[i][j][nzn-2] = 0.0;
          //+//          vectorZ[i][j][nzn-2] = 0.0;
        }
      break;
  }
}


void EMfields3D::UpdateRHOcs(Grid * grid) {

  double r = 1.0;

  double xmin = 0.0;
  double xmax = Lx;
  double rmin = 1.0;
  double rmax = 1.0;

  for (int is = 0; is < ns; is++)
    for (int i=0; i<nxc-1; i++)
      for (int j=0; j<nyc-1; j++)
        for (int k=0; k<nzc-1; k++) {
          double x = grid->getXN(i,j,k);
          r = rmin + (rmax-rmin) * (xmax - x) / (xmax - xmin);
          if (r<xmin) r = rmax;
          if (r>xmax) r = rmin;
          rhocs[is][i][j][k] = (qom[is]/fabs(qom[is]))*(r/FourPI);
        }
    //grid->interpN2C(rhocs, is, rhons);
}

void EMfields3D::UpdateFext(int cycle, VirtualTopology3D * vct) {

  /* -- NOTE: Hardcoded option -- */
  enum   {NONE,LINEAR,STAIRCASE};
  int    utype = NONE;
  /* -- END NOTE -- */

  double t_beg = 1.0;
  double t_end = 1000.0;
  double Fmin  = 1.0;
  double Fmax  = 1.0;
  //double Omin  = 3.0e-5;
  //double Omax  = 1.0e-3;
  double m;
  double b;

  if (utype==LINEAR) {
    double m = (Fmax - Fmin) / (t_end - t_beg);
    double b = Fmax - m*t_end;
    Fext     = m  * cycle + b;
    //GMREStol = Omin + GMREStol/2.0;
  }
  else if (utype==STAIRCASE) {
    // Staircase function in 10 steps:
    if (cycle%int((t_end-t_beg)/10) == 0) Fext     += fabs(Fmax-Fmin)/10.0;
    //if (cycle%int((t_end-t_beg)/10) == 0) GMREStol  = Omin + GMREStol/2.0;
  }

  if (cycle < t_beg) Fext = Fmin;
  if (cycle > t_end) Fext = Fmax;
  if (cycle == 0)    Fext = Fmin;
  //if (cycle < t_beg) GMREStol = Omax;
  //if (cycle > t_end) GMREStol = Omin;

  if (vct->getCartesian_rank() == 0) cout << " Fext = " << Fext << ", GMREStol = " << GMREStol << endl;
  //return GMREStol;

}

void EMfields3D::UpdateFzro(int cycle, VirtualTopology3D * vct) {

  /* -- NOTE: Hardcoded option -- */
  enum   {NONE,LINEAR,STAIRCASE};
  int    utype = LINEAR;
  /* -- END NOTE -- */

  double t_beg = 0.0;
  double t_end = 1.0;
  double Fmin  = 1.0;
  double Fmax  = 1.0;
  //double Omin  = 3.0e-5;
  //double Omax  = 1.0e-3;
  double m;
  double b;

  if (utype==LINEAR) {
    double m = (Fmax - Fmin) / (t_end - t_beg);
    double b = Fmax - m*t_end;
    Fzro     = m  * cycle + b;
    //GMREStol = Omin + GMREStol/2.0;
  }
  else if (utype==STAIRCASE) {
    // Staircase function in 10 steps:
    if (cycle%int((t_end-t_beg)/10) == 0) Fzro     += fabs(Fmax-Fmin)/10.0;
    //if (cycle%int((t_end-t_beg)/10) == 0) GMREStol  = Omin + GMREStol/2.0;
  }

  if (cycle < t_beg) Fzro = Fmin;
  if (cycle > t_end) Fzro = Fmax;
  if (cycle == 0)    Fzro = Fmin;
  //if (cycle < t_beg) GMREStol = Omax;
  //if (cycle > t_end) GMREStol = Omin;

  if (vct->getCartesian_rank() == 0) cout << " Fzro = " << Fzro << ", GMREStol = " << GMREStol << endl;
  //return GMREStol;

}


/*! get Fext */
double EMfields3D::getFext() {
  return (Fext);
}

/*! get Fzro */
double EMfields3D::getFzro() {
  return (Fzro);
}

/* get Fpext */
bool EMfields3D::getParticleExternalForce() {
  return (Fpext);
}

/*! get Ex(X,Y,Z) */
double &EMfields3D::getEx(int indexX, int indexY, int indexZ) const {
  return (Ex[indexX][indexY][indexZ]);
}
/*! get Electric field component X array */
double ***EMfields3D::getEx() {
  return (Ex);
}
double ***EMfields3D::getExth() {
  return (Exth);
}
/*! get Electric Field component X array cell without the ghost cells */
double ***EMfields3D::getExc() {

  for (int i = 0; i < nxc; i++)
    for (int j = 0; j < nyc; j++)
      for (int k = 0; k < nzc; k++)
        arr[i][j][k] = .125 * (Ex[i][j][k]     + 
                               Ex[i + 1][j][k] + 
                               Ex[i][j + 1][k] + 
                               Ex[i][j][k + 1] + 
                               Ex[i + 1][j + 1][k] + 
                               Ex[i + 1][j][k + 1] + 
                               Ex[i][j + 1][k + 1] + 
                               Ex[i + 1][j + 1][k + 1]);

  return arr;
}
/*! get smoothed Electric field component X array */
double ***EMfields3D::getExsm(Collective * col, VirtualTopology3D * vct) {

  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Ex[i][j][k];

  if (col->getSmoothType() == "directional") {
      applySmoothing_dir(arr, nxn, nyn, nzn, vct, col, 0, Smooth);
  }
  else {
      applySmoothing(arr, nxn, nyn, nzn, vct, col, 0, Smooth);
  }

  return arr;
}

/*! get Ey(X,Y,Z) */
double &EMfields3D::getEy(int indexX, int indexY, int indexZ) const {
  return (Ey[indexX][indexY][indexZ]);
}
/*! get Electric field component Y array */
double ***EMfields3D::getEy() {
  return (Ey);
}
double ***EMfields3D::getEyth() {
  return (Eyth);
}
/*! get Electric Field component Y array cell without the ghost cells */
double ***EMfields3D::getEyc() {

  for (int i = 0; i < nxc; i++)
    for (int j = 0; j < nyc; j++)
      for (int k = 0; k < nzc; k++)
        arr[i][j][k] = .125 * (Ey[i][j][k]     + 
                               Ey[i + 1][j][k] + 
                               Ey[i][j + 1][k] + 
                               Ey[i][j][k + 1] + 
                               Ey[i + 1][j + 1][k] + 
                               Ey[i + 1][j][k + 1] + 
                               Ey[i][j + 1][k + 1] + 
                               Ey[i + 1][j + 1][k + 1]);
  return arr;
}
/*! get smoothed Electric field component Y array */
double ***EMfields3D::getEysm(Collective * col, VirtualTopology3D * vct) {

  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Ey[i][j][k];

  if (col->getSmoothType() == "directional") {
      applySmoothing_dir(arr, nxn, nyn, nzn, vct, col, 1, Smooth);
  }
  else {
      applySmoothing(arr, nxn, nyn, nzn, vct, col, 1, Smooth);
  }

  return arr;
}
/*! get Ez(X,Y,Z) */
double &EMfields3D::getEz(int indexX, int indexY, int indexZ) const {
  return (Ez[indexX][indexY][indexZ]);
}
/*! get Electric field component Z array */
double ***EMfields3D::getEz() {
  return (Ez);
}
double ***EMfields3D::getEzth() {
  return (Ezth);
}
/*! get Electric Field component Z array cell without the ghost cells */
double ***EMfields3D::getEzc() {

  for (int i = 0; i < nxc; i++)
    for (int j = 0; j < nyc; j++)
      for (int k = 0; k < nzc; k++)
        arr[i][j][k] = .125 * (Ez[i][j][k]     +
                               Ez[i + 1][j][k] +
                               Ez[i][j + 1][k] +
                               Ez[i][j][k + 1] +
                               Ez[i + 1][j + 1][k] +
                               Ez[i + 1][j][k + 1] +
                               Ez[i][j + 1][k + 1] +
                               Ez[i + 1][j + 1][k + 1]);

  return arr;
}
/*! get smoothed Electric field component Z array */
double ***EMfields3D::getEzsm(Collective * col, VirtualTopology3D * vct) {

  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Ez[i][j][k];

  if (col->getSmoothType() == "directional") {
      applySmoothing_dir(arr, nxn, nyn, nzn, vct, col, 2, Smooth);
  }
  else {
      applySmoothing(arr, nxn, nyn, nzn, vct, col, 2, Smooth);
  }

  return arr;
}
/*! get Bx(X,Y,Z) */
double &EMfields3D::getBx(int indexX, int indexY, int indexZ) const {
  return (Bxn[indexX][indexY][indexZ]);
}
/*! get Magnetic Field component X array */
double ***EMfields3D::getBx() {
  return (Bxn);
}
/*! get Magnetic Field component X array cell without the ghost cells */
double EMfields3D::getBxc(int i, int j, int k) {
  return (Bxc[i][j][k]);
}
/*! get Magnetic Field component X array cell without the ghost cells */
double ***EMfields3D::getBxc() {
  return (Bxc);
}
/*! get By(X,Y,Z) */
double &EMfields3D::getBy(int indexX, int indexY, int indexZ) const {
  return (Byn[indexX][indexY][indexZ]);
}
/*! get Magnetic Field component Y array */
double ***EMfields3D::getBy() {
  return (Byn);
}
/*! get Magnetic Field component Y array cell without the ghost cells */
double EMfields3D::getByc(int i, int j, int k) {
  return (Byc[i][j][k]);
}
/*! get Magnetic Field component Y array cell without the ghost cells */
double ***EMfields3D::getByc() {
  return (Byc);
}
/*! get Bz(X,Y,Z) */
double &EMfields3D::getBz(int indexX, int indexY, int indexZ) const {
  return (Bzn[indexX][indexY][indexZ]);
}
/*! get Magnetic Field component Z array */
double ***EMfields3D::getBz() {
  return (Bzn);
}
/*! get Magnetic Field component Z array cell without the ghost cells */
double EMfields3D::getBzc(int i, int j, int k) {
  return (Bzc[i][j][k]);
}
/*! get Magnetic Field component Z array cell without the ghost cells */
double ***EMfields3D::getBzc() {
  return (Bzc);
}
/*! get particle external force component X array */
double ***EMfields3D::getFpextx(Collective * col, VirtualTopology3D * vct) {

  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Fpextx[i][j][k];

//  if (col->getSmoothType() == "directional") {
//      applySmoothing_dir(arr, nxn, nyn, nzn, vct, col, 0, Smooth);
//  }
//  else {
//      applySmoothing(arr, nxn, nyn, nzn, vct, col, 0, Smooth);
//  }

  return arr;
}
/*! get particle external force component Y array */
double ***EMfields3D::getFpexty(Collective * col, VirtualTopology3D * vct) {

  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Fpexty[i][j][k];

//  if (col->getSmoothType() == "directional") {
//      applySmoothing_dir(arr, nxn, nyn, nzn, vct, col, 1, Smooth);
//  }
//  else {
//      applySmoothing(arr, nxn, nyn, nzn, vct, col, 1, Smooth);
//  }

  return arr;
}
/*! get particle external force component Z array */
double ***EMfields3D::getFpextz(Collective * col, VirtualTopology3D * vct) {

  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Fpextz[i][j][k];

//  if (col->getSmoothType() == "directional") {
//      applySmoothing_dir(arr, nxn, nyn, nzn, vct, col, 2, Smooth);
//  }
//  else {
//      applySmoothing(arr, nxn, nyn, nzn, vct, col, 2, Smooth);
//  }

  return arr;
}

/*! get Fourier coefficients */
std::complex<double> **EMfields3D::getaaF() {
  return (aaFourier);
}

/*! get rhoc(X,Y,Z) */
double &EMfields3D::getRHOc(int indexX, int indexY, int indexZ) const {
  return (rhoc[indexX][indexY][indexZ]);
} double ***EMfields3D::getRHOc() {
  return (rhoc);
}
/*! get rhoc(X,Y,Z) */
double &EMfields3D::getRHOc_avg(int indexX, int indexY, int indexZ) const {
  return (rhoc_avg[indexX][indexY][indexZ]);
} double ***EMfields3D::getRHOc_avg() {
  return (rhoc_avg);
}
/*! get density on node(indexX,indexY,indexZ) */
double &EMfields3D::getRHOn(int indexX, int indexY, int indexZ) const {
  return (rhon[indexX][indexY][indexZ]);
}
/*! get density array defined on nodes */
double ***EMfields3D::getRHOn() {
  return (rhon);
}
/*! get rhos(X,Y,Z) : density for species */
double &EMfields3D::getRHOns(int indexX, int indexY, int indexZ, int is) const {
  return (rhons[is][indexX][indexY][indexZ]);
}
/*! SPECIES: get density array defined on center cells */
double &EMfields3D::getRHOcs(int indexX, int indexY, int indexZ, int is) const {
  return (rhocs[is][indexX][indexY][indexZ]);
}
/*! SPECIES: get density array defined on center cells */
double ****& EMfields3D::getRHOcs() {
  return (rhocs);
}
/*! get density array defined on nodes */
double ****EMfields3D::getRHOns() {
  return (rhons);
}
/*! get density array defined on nodes for one species */
double ***& EMfields3D::getRHOns(int is) {
  return (rhons[is]);
}
/*! get particle array defined on nodes for one species */
double ***& EMfields3D::getNns(int is) {
  return (Nns[is]);
}
double **** EMfields3D::getNns() {
  return (Nns);
}
/*! get species density component X array cell without the ghost cells */
double ***EMfields3D::getRHOcs(int is) {
  for (int i = 0; i < nxc; i++)
    for (int j = 0; j < nyc; j++)
      for (int k = 0; k < nzc; k++)
        arr[i][j][k] = .125 * (rhons[is][i][j][k]     +
                               rhons[is][i + 1][j][k] +
                               rhons[is][i][j + 1][k] +
                               rhons[is][i][j][k + 1] +
                               rhons[is][i + 1][j + 1][k] +
                               rhons[is][i + 1][j][k + 1] +
                               rhons[is][i][j + 1][k + 1] +
                               rhons[is][i + 1][j + 1][k + 1]);

  return arr;
}

double ***& EMfields3D::getRHOcs(int is, int dummy) {
  return (rhocs[is]);
}

double ***EMfields3D::getRhotilde(int is) {
  return rhotilde[is];
}

/*! get ResDiv(X,Y,Z) */

double &EMfields3D::getResDiv(int indexX, int indexY, int indexZ, int is) const {
  return (resdiv[is][indexX][indexY][indexZ]);
} double ***EMfields3D::getResDiv(int is) {
  return (resdiv[is]);
}


/*! get Bx_ext(X,Y,Z)  */
double &EMfields3D::getBx_ext(int indexX, int indexY, int indexZ) const{
  return(Bx_ext[indexX][indexY][indexZ]);
}
/*!  get By_ext(X,Y,Z) */
double &EMfields3D::getBy_ext(int indexX, int indexY, int indexZ) const{
  return(By_ext[indexX][indexY][indexZ]);
}
/*!  get Bz_ext(X,Y,Z) */
double &EMfields3D::getBz_ext(int indexX, int indexY, int indexZ) const{
  return(Bz_ext[indexX][indexY][indexZ]);
}

double ***&EMfields3D::getBx_ext_io() {
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Fext * Bx_ext[i][j][k];

  return arr;
}
double ***&EMfields3D::getBy_ext_io() {
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Fext * By_ext[i][j][k];

  return arr;
}
double ***&EMfields3D::getBz_ext_io() {
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Fext * Bz_ext[i][j][k];

  return arr;
}

/*! get Bx_ext  */
double ***EMfields3D::getBx_ext() {
  return(Bx_ext);
}
/*!  get By_ext */
double ***EMfields3D::getBy_ext() {
  return(By_ext);
}
/*!  get Bz_ext */
double ***EMfields3D::getBz_ext() {
  return(Bz_ext);
}
/*! get Bxc_ext  */
double ***EMfields3D::getBxc_ext() {
  return(Bxc_ext);
}
/*!  get Byc_ext */
double ***EMfields3D::getByc_ext() {
  return(Byc_ext);
}
/*!  get Bzc_ext */
double ***EMfields3D::getBzc_ext() {
  return(Bzc_ext);
}

/*! get Ex_ext  */
double ***EMfields3D::getEx_ext() {
  return(Ex_ext);
}
/*!  get Ey_ext */
double ***EMfields3D::getEy_ext() {
  return(Ey_ext);
}
/*!  get Ez_ext */
double ***EMfields3D::getEz_ext() {
  return(Ez_ext);
}

double ***&EMfields3D::getBxTot() {
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Bxn[i][j][k] + Fext * Bx_ext[i][j][k];

  return arr;
}
double ***&EMfields3D::getByTot() {
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Byn[i][j][k] + Fext * By_ext[i][j][k];

  return arr;
}
double ***&EMfields3D::getBzTot() {
  for (int i = 0; i < nxn; i++)
    for (int j = 0; j < nyn; j++)
      for (int k = 0; k < nzn; k++)
        arr[i][j][k] = Bzn[i][j][k] + Fext * Bz_ext[i][j][k];

  return arr;
}

double*** EMfields3D::getDivE() {
  return divE;
}

double*** EMfields3D::getPhiGauss() {
  return phiGauss;
}

double*** EMfields3D::getRhoeGauss() {
  return rhoeGauss;
}

double*** EMfields3D::getDivB() {
  return divB;
}


double*** EMfields3D::getQrem(int is) {
  return Qrem[is];
}
double**** EMfields3D::getQrem() {
  return Qrem;
}

double*** EMfields3D::getTmpX() {
  return tempX;
}

double ***EMfields3D::getRhoAverage() {
  return rhon_average;
}

double ***EMfields3D::getDivAverage() {
  return divE_average;
}

double ***EMfields3D::getRHOc_avg_sp(int is) {
  return rhoc_avg_sp[is];;
}

/*! SPECIES: get pressure tensor component XX defined on nodes */
double ****EMfields3D::getpXXsn() {
  return (pXXsn);
}
/*! SPECIES: get pressure tensor component XY defined on nodes */
double ****EMfields3D::getpXYsn() {
  return (pXYsn);
}
/*! SPECIES: get pressure tensor component XZ defined on nodes */
double ****EMfields3D::getpXZsn() {
  return (pXZsn);
}
/*! SPECIES: get pressure tensor component YY defined on nodes */
double ****EMfields3D::getpYYsn() {
  return (pYYsn);
}
/*! SPECIES: get pressure tensor component YZ defined on nodes */
double ****EMfields3D::getpYZsn() {
  return (pYZsn);
}
/*! SPECIES: get pressure tensor component ZZ defined on nodes */
double ****EMfields3D::getpZZsn() {
  return (pZZsn);
}

/*! get current -Direction X */
double &EMfields3D::getJxh(int indexX, int indexY, int indexZ) const {
  return (Jxh[indexX][indexY][indexZ]);
}
/*! get current array X component * */
double ***EMfields3D::getJxh() {
  return (Jxh);
}
double ***EMfields3D::getJx_ext() {
  return (Jx_ext);
}
/*! get current -Direction Y */
double &EMfields3D::getJyh(int indexX, int indexY, int indexZ) const {
  return (Jyh[indexX][indexY][indexZ]);
}
/*! get current array Y component * */
double ***EMfields3D::getJyh() {
  return (Jyh);
}
double ***EMfields3D::getJy_ext() {
  return (Jy_ext);
}
/*! get current -Direction Z */
double &EMfields3D::getJzh(int indexX, int indexY, int indexZ) const {
  return (Jzh[indexX][indexY][indexZ]);
}
/*! get current array Z component * */
double ***EMfields3D::getJzh() {
  return (Jzh);
}
double ***EMfields3D::getJz_ext() {
  return (Jz_ext);
}

/*! get current -Direction X */
double &EMfields3D::getJxs(int indexX, int indexY, int indexZ, int is) const {
  return (Jxs[is][indexX][indexY][indexZ]);
}
/*! get current array X component * */
double ****EMfields3D::getJxs() {
  return (Jxs);
}
double ***EMfields3D::getJxs(int is) {
  return (Jxs[is]);
}
/*! get current -Direction Y */
double &EMfields3D::getJys(int indexX, int indexY, int indexZ, int is) const {
  return (Jys[is][indexX][indexY][indexZ]);
}
/*! get current array Y component * */
double ****EMfields3D::getJys() {
  return (Jys);
}
double ***EMfields3D::getJys(int is) {
  return (Jys[is]);
}
/*! get current -Direction Z */
double &EMfields3D::getJzs(int indexX, int indexY, int indexZ, int is) const {
  return (Jzs[is][indexX][indexY][indexZ]);
}
/*! get current array Z component * */
double ****EMfields3D::getJzs() {
  return (Jzs);
}
double ***EMfields3D::getJzs(int is) {
  return (Jzs[is]);
}

/* get the pressure tensor */
double ***EMfields3D::getPxx(int is) { return pXXsn[is]; }
double ***EMfields3D::getPxy(int is) { return pXYsn[is]; }
double ***EMfields3D::getPxz(int is) { return pXZsn[is]; }
double ***EMfields3D::getPyy(int is) { return pYYsn[is]; }
double ***EMfields3D::getPyz(int is) { return pYZsn[is]; }
double ***EMfields3D::getPzz(int is) { return pZZsn[is]; }


double EMfields3D::getJxcs (int i,int j,int k,int is) {
  double ret = .125 * (Jxs[is][i][j][k]     +
                       Jxs[is][i + 1][j][k] +
                       Jxs[is][i][j + 1][k] +
                       Jxs[is][i][j][k + 1] +
                       Jxs[is][i + 1][j + 1][k] +
                       Jxs[is][i + 1][j][k + 1] +
                       Jxs[is][i][j + 1][k + 1] +
                       Jxs[is][i + 1][j + 1][k + 1]);

  return ret;
}

double EMfields3D::getJycs (int i,int j,int k,int is) {
  double ret = .125 * (Jys[is][i][j][k]     +
                       Jys[is][i + 1][j][k] +
                       Jys[is][i][j + 1][k] +
                       Jys[is][i][j][k + 1] +
                       Jys[is][i + 1][j + 1][k] +
                       Jys[is][i + 1][j][k + 1] +
                       Jys[is][i][j + 1][k + 1] +
                       Jys[is][i + 1][j + 1][k + 1]);

  return ret;
}

double EMfields3D::getJzcs (int i,int j,int k,int is) {
  double ret = .125 * (Jzs[is][i][j][k]     +
                       Jzs[is][i + 1][j][k] +
                       Jzs[is][i][j + 1][k] +
                       Jzs[is][i][j][k + 1] +
                       Jzs[is][i + 1][j + 1][k] +
                       Jzs[is][i + 1][j][k + 1] +
                       Jzs[is][i][j + 1][k + 1] +
                       Jzs[is][i + 1][j + 1][k + 1]);

  return ret;
}

/*! get Rhos source state at physical location (X,Y,Z) for species is*/
double EMfields3D::getRHOs_rs(Grid *grid, double x, double y, double z, int is) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;


        const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;

          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;


          Lamp =  weight000 * (rhons_rs[is][ix][iy][iz]);
          Lamp += weight001 * (rhons_rs[is][ix][iy][iz - 1]);
          Lamp += weight010 * (rhons_rs[is][ix][iy - 1][iz]);
          Lamp += weight011 * (rhons_rs[is][ix][iy - 1][iz -1]);
          Lamp += weight100 * (rhons_rs[is][ix - 1][iy][iz]);
          Lamp += weight101 * (rhons_rs[is][ix - 1][iy][iz - 1]);
          Lamp += weight110 * (rhons_rs[is][ix - 1][iy - 1][iz]);
          Lamp += weight111 * (rhons_rs[is][ix - 1][iy - 1][iz - 1]);

   return(Lamp);
}
/* Return charge density at a cell for a species from the reference state */
double EMfields3D::getRHOcs_rs (int i,int j,int k,int is) {
    double ret =  0.125*(rhons_rs[is][i][j][k]+
                rhons_rs[is][i + 1][j][k] +
                rhons_rs[is][i][j + 1][k] +
            rhons_rs[is][i][j][k + 1] +
            rhons_rs[is][i + 1][j + 1][k] +
            rhons_rs[is][i + 1][j][k + 1] +
            rhons_rs[is][i][j + 1][k + 1] +
            rhons_rs[is][i + 1][j + 1][k + 1]);
    return ret;
}
/* Return current Jx at a cell for a species from the reference state */
double EMfields3D::getJxcs_rs (int i,int j,int k,int is) {
  double ret = .125 * (Jxs_rs[is][i][j][k]     +
                       Jxs_rs[is][i + 1][j][k] +
                       Jxs_rs[is][i][j + 1][k] +
                       Jxs_rs[is][i][j][k + 1] +
                       Jxs_rs[is][i + 1][j + 1][k] +
                       Jxs_rs[is][i + 1][j][k + 1] +
                       Jxs_rs[is][i][j + 1][k + 1] +
                       Jxs_rs[is][i + 1][j + 1][k + 1]);

//  if (case_run == "GEM" )
//    return rhocs_rs[is][i][j][k] * u0[is];
//  else
    return ret;
}

/* Return current Jy at a cell for a species from the reference state */
double EMfields3D::getJycs_rs (int i,int j,int k,int is) {
  double ret = .125 * (Jys_rs[is][i][j][k]     +
                       Jys_rs[is][i + 1][j][k] +
                       Jys_rs[is][i][j + 1][k] +
                       Jys_rs[is][i][j][k + 1] +
                       Jys_rs[is][i + 1][j + 1][k] +
                       Jys_rs[is][i + 1][j][k + 1] +
                       Jys_rs[is][i][j + 1][k + 1] +
                       Jys_rs[is][i + 1][j + 1][k + 1]);

//  if (case_run == "GEM" )
//    return rhocs_rs[is][i][j][k] * v0[is];
//  else
    return ret;
}


/* Return current Jz at a cell for a species from the reference state */
double EMfields3D::getJzcs_rs (int i,int j,int k,int is) {
  double ret = .125 * (Jzs_rs[is][i][j][k]     +
                       Jzs_rs[is][i + 1][j][k] +
                       Jzs_rs[is][i][j + 1][k] +
                       Jzs_rs[is][i][j][k + 1] +
                       Jzs_rs[is][i + 1][j + 1][k] +
                       Jzs_rs[is][i + 1][j][k + 1] +
                       Jzs_rs[is][i][j + 1][k + 1] +
                       Jzs_rs[is][i + 1][j + 1][k + 1]);
//  if (case_run == "GEM" )
//    return rhocs_rs[is][i][j][k] * w0[is];
//  else
    return ret;
}

/*! get Jx source state at physical location (X,Y,Z) */
double EMfields3D::getUxs_rs(Grid *grid, double x, double y, double z, int is) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;


        const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
        const double small = 1e-10*qom[is] / fabs(qom[is]);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;

          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;

          Lamp =  weight000 * (Jxs_rs[is][ix][iy][iz]             ) / (rhons_rs[is][ix][iy][iz] + small);
          Lamp += weight001 * (Jxs_rs[is][ix][iy][iz - 1]         ) / (rhons_rs[is][ix][iy][iz - 1] + small);
          Lamp += weight010 * (Jxs_rs[is][ix][iy - 1][iz]         ) / (rhons_rs[is][ix][iy - 1][iz] + small);
          Lamp += weight011 * (Jxs_rs[is][ix][iy - 1][iz - 1]     ) / (rhons_rs[is][ix][iy - 1][iz -1] + small);
          Lamp += weight100 * (Jxs_rs[is][ix - 1][iy][iz]         ) / (rhons_rs[is][ix - 1][iy][iz] + small);
          Lamp += weight101 * (Jxs_rs[is][ix - 1][iy][iz - 1]     ) / (rhons_rs[is][ix - 1][iy][iz - 1] + small);
          Lamp += weight110 * (Jxs_rs[is][ix - 1][iy - 1][iz]     ) / (rhons_rs[is][ix - 1][iy - 1][iz] + small);
          Lamp += weight111 * (Jxs_rs[is][ix - 1][iy - 1][iz - 1] ) / (rhons_rs[is][ix - 1][iy - 1][iz - 1] + small);

   return(Lamp);
}
/*! get Jy source state at physical location (X,Y,Z) */
double EMfields3D::getUys_rs(Grid *grid, double x, double y, double z, int is) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;


        const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
        const double small = 1e-10*qom[is] / fabs(qom[is]);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;

          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;


          Lamp =  weight000 * (Jys_rs[is][ix][iy][iz]             ) / (rhons_rs[is][ix][iy][iz] + small);
          Lamp += weight001 * (Jys_rs[is][ix][iy][iz - 1]         ) / (rhons_rs[is][ix][iy][iz - 1] + small);
          Lamp += weight010 * (Jys_rs[is][ix][iy - 1][iz]         ) / (rhons_rs[is][ix][iy - 1][iz] + small);
          Lamp += weight011 * (Jys_rs[is][ix][iy - 1][iz - 1]     ) / (rhons_rs[is][ix][iy - 1][iz -1] + small);
          Lamp += weight100 * (Jys_rs[is][ix - 1][iy][iz]         ) / (rhons_rs[is][ix - 1][iy][iz] + small);
          Lamp += weight101 * (Jys_rs[is][ix - 1][iy][iz - 1]     ) / (rhons_rs[is][ix - 1][iy][iz - 1] + small);
          Lamp += weight110 * (Jys_rs[is][ix - 1][iy - 1][iz]     ) / (rhons_rs[is][ix - 1][iy - 1][iz] + small);
          Lamp += weight111 * (Jys_rs[is][ix - 1][iy - 1][iz - 1] ) / (rhons_rs[is][ix - 1][iy - 1][iz - 1] + small);

   return(Lamp);
}
/*! get Jz source state at physical location (X,Y,Z) */
double EMfields3D::getUzs_rs(Grid *grid, double x, double y, double z, int is) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;


        const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
        const double small = 1e-10*qom[is] / fabs(qom[is]);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;

          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;


          Lamp =  weight000 * (Jzs_rs[is][ix][iy][iz]             ) / (rhons_rs[is][ix][iy][iz] + small);
          Lamp += weight001 * (Jzs_rs[is][ix][iy][iz - 1]         ) / (rhons_rs[is][ix][iy][iz - 1] + small);
          Lamp += weight010 * (Jzs_rs[is][ix][iy - 1][iz]         ) / (rhons_rs[is][ix][iy - 1][iz] + small);
          Lamp += weight011 * (Jzs_rs[is][ix][iy - 1][iz - 1]     ) / (rhons_rs[is][ix][iy - 1][iz -1] + small);
          Lamp += weight100 * (Jzs_rs[is][ix - 1][iy][iz]         ) / (rhons_rs[is][ix - 1][iy][iz] + small);
          Lamp += weight101 * (Jzs_rs[is][ix - 1][iy][iz - 1]     ) / (rhons_rs[is][ix - 1][iy][iz - 1] + small);
          Lamp += weight110 * (Jzs_rs[is][ix - 1][iy - 1][iz]     ) / (rhons_rs[is][ix - 1][iy - 1][iz] + small);
          Lamp += weight111 * (Jzs_rs[is][ix - 1][iy - 1][iz - 1] ) / (rhons_rs[is][ix - 1][iy - 1][iz - 1] + small);

   return(Lamp);
}
/* Return current Ux at a node for a species from the reference state */
double EMfields3D::getUxs_rs (int i,int j,int k,int is) {
  double ret = .125 * (Jxs_rs[is][i][j][k]  / (rhons_rs[is][i][j][k] +1e-10*qom[is])   +
                       Jxs_rs[is][i + 1][j][k] / (rhons_rs[is][i+1][j][k] +1e-10*qom[is]) +
                       Jxs_rs[is][i][j + 1][k] / (rhons_rs[is][i][j+1][k] +1e-10*qom[is])+
                       Jxs_rs[is][i][j][k + 1] / (rhons_rs[is][i][j][k+1] +1e-10*qom[is])+
                       Jxs_rs[is][i + 1][j + 1][k] / (rhons_rs[is][i+1][j+1][k] +1e-10*qom[is])+
                       Jxs_rs[is][i + 1][j][k + 1] / (rhons_rs[is][i+1][j][k+1] +1e-10*qom[is])+
                       Jxs_rs[is][i][j + 1][k + 1] / (rhons_rs[is][i][j+1][k+1] +1e-10*qom[is])+
                       Jxs_rs[is][i + 1][j + 1][k + 1]/ (rhons_rs[is][i+1][j+1][k+1] +1e-10*qom[is]));

//  if (case_run == "GEM" )
//    return rhocs_rs[is][i][j][k] * v0[is];
//  else
    return ret;
}
/* Return current Uy at a node for a species from the reference state */
double EMfields3D::getUys_rs (int i,int j,int k,int is) {
  double ret = .125 * (Jys_rs[is][i][j][k]  / (rhons_rs[is][i][j][k] +1e-10*qom[is])   +
                       Jys_rs[is][i + 1][j][k] / (rhons_rs[is][i+1][j][k] +1e-10*qom[is]) +
                       Jys_rs[is][i][j + 1][k] / (rhons_rs[is][i][j+1][k] +1e-10*qom[is])+
                       Jys_rs[is][i][j][k + 1] / (rhons_rs[is][i][j][k+1] +1e-10*qom[is])+
                       Jys_rs[is][i + 1][j + 1][k] / (rhons_rs[is][i+1][j+1][k] +1e-10*qom[is])+
                       Jys_rs[is][i + 1][j][k + 1] / (rhons_rs[is][i+1][j][k+1] +1e-10*qom[is])+
                       Jys_rs[is][i][j + 1][k + 1] / (rhons_rs[is][i][j+1][k+1] +1e-10*qom[is])+
                       Jys_rs[is][i + 1][j + 1][k + 1]/ (rhons_rs[is][i+1][j+1][k+1] +1e-10*qom[is]));

//  if (case_run == "GEM" )
//    return rhocs_rs[is][i][j][k] * v0[is];
//  else
    return ret;
}
/* Return current Uy at a node for a species from the reference state */
double EMfields3D::getUzs_rs (int i,int j,int k,int is) {
  double small = 1e-30;
  double ret = .125 * (Jzs_rs[is][i][j][k]  / (rhons_rs[is][i][j][k] +small*qom[is])   +
                       Jzs_rs[is][i + 1][j][k] / (rhons_rs[is][i+1][j][k] +small*qom[is]) +
                       Jzs_rs[is][i][j + 1][k] / (rhons_rs[is][i][j+1][k] +small*qom[is])+
                       Jzs_rs[is][i][j][k + 1] / (rhons_rs[is][i][j][k+1] +small*qom[is])+
                       Jzs_rs[is][i + 1][j + 1][k] / (rhons_rs[is][i+1][j+1][k] +small*qom[is])+
                       Jzs_rs[is][i + 1][j][k + 1] / (rhons_rs[is][i+1][j][k+1] +small*qom[is])+
                       Jzs_rs[is][i][j + 1][k + 1] / (rhons_rs[is][i][j+1][k+1] +small*qom[is])+
                       Jzs_rs[is][i + 1][j + 1][k + 1]/ (rhons_rs[is][i+1][j+1][k+1] +small*qom[is]));

//  if (case_run == "GEM" )
//    return rhocs_rs[is][i][j][k] * v0[is];
//  else
    return ret;
}
/*! get the Energy Fluxes */
double ***& EMfields3D::getEFxs(int is) {
  return (EFxs[is]);
}
double ***& EMfields3D::getEFys(int is) {
  return (EFys[is]);
}
double ***& EMfields3D::getEFzs(int is) {
  return (EFzs[is]);
}

/*! get the Energy Fluxes */
double **** EMfields3D::getEFxs() {
  return (EFxs);
}
double **** EMfields3D::getEFys() {
  return (EFys);
}
double **** EMfields3D::getEFzs() {
  return (EFzs);
}

/*! get the Heat Fluxes */
double ***& EMfields3D::getQxxxs(int is) {
  return (Qxxxs[is]);
}
double **** EMfields3D::getQxxxs() {
  return (Qxxxs);
}
double ***& EMfields3D::getQxxys(int is) {
  return (Qxxys[is]);
}
double **** EMfields3D::getQxxys() {
  return (Qxxys);
}
double ***& EMfields3D::getQxyys(int is) {
  return (Qxyys[is]);
}
double **** EMfields3D::getQxyys() {
  return (Qxyys);
}
double ***& EMfields3D::getQxzzs(int is) {
  return (Qxzzs[is]);
}
double **** EMfields3D::getQxzzs() {
  return (Qxzzs);
}
double ***& EMfields3D::getQyyys(int is) {
  return (Qyyys[is]);
}
double **** EMfields3D::getQyyys() {
  return (Qyyys);
}
double ***& EMfields3D::getQyzzs(int is) {
  return (Qyzzs[is]);
}
double **** EMfields3D::getQyzzs() {
  return (Qyzzs);
}
double ***& EMfields3D::getQzzzs(int is) {
  return (Qzzzs[is]);
}
double **** EMfields3D::getQzzzs() {
  return (Qzzzs);
}
double ***& EMfields3D::getQxyzs(int is) {
  return (Qxyzs[is]);
}
double **** EMfields3D::getQxyzs() {
  return (Qxyzs);
}
double ***& EMfields3D::getQxxzs(int is) {
  return (Qxxzs[is]);
}
double **** EMfields3D::getQxxzs() {
  return (Qxxzs);
}
double ***& EMfields3D::getQyyzs(int is) {
  return (Qyyzs[is]);
}
double **** EMfields3D::getQyyzs() {
  return (Qyyzs);
}




/*! get the electric field energy */
double EMfields3D::getEenergy(void) {
  double localEenergy = 0.0;
  double totalEenergy = 0.0;

  double err; 

  for (int i = 1; i < nxn-2 ; i++)
    for (int j = 1; j < nyn-2 ; j++)
      for (int k = 1; k < nzn-2 ; k++) {
        localEenergy += .5*(Ex[i][j][k] * Ex[i][j][k] + Ey[i][j][k] * Ey[i][j][k] + Ez[i][j][k] * Ez[i][j][k]) / (FourPI*invVOLn[i][j][k]);
        //localEenergy += dx * dy * dz * (Ex[i][j][k]*Exth[i][j][k] + Ey[i][j][k]*Eyth[i][j][k] + Ez[i][j][k]*Ezth[i][j][k]) / (FourPI);
      }

  MPI_Allreduce(&localEenergy, &totalEenergy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalEenergy);

}

/*! get the total magnetic field energy */
double EMfields3D::getBtotenergy(void) {
  double localBenergy = 0.0;
  double totalBenergy = 0.0;
  double Bxt = 0.0;
  double Byt = 0.0;
  double Bzt = 0.0;

  for (int i = 1; i < nxc-1; i++)
    for (int j = 1; j < nyc-1; j++)
      for (int k = 1; k < nzc-1; k++) {
        Bxt = Bxc[i][j][k] + Fext*Bxc_ext[i][j][k];
        Byt = Byc[i][j][k] + Fext*Byc_ext[i][j][k];
        Bzt = Bzc[i][j][k] + Fext*Bzc_ext[i][j][k];
        localBenergy += .5*(Bxt*Bxt + Byt*Byt + Bzt*Bzt)/(FourPI*invVOLc[i][j][k]);
      }



  MPI_Allreduce(&localBenergy, &totalBenergy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalBenergy);
}

/*! get the total magnetic field energy */
double EMfields3D::getBintenergy(void) {
  double localBenergy = 0.0;
  double totalBenergy = 0.0;
  double Bxt = 0.0;
  double Byt = 0.0;
  double Bzt = 0.0;

  for (int i = 1; i < nxc-1; i++)
    for (int j = 1; j < nyc-1; j++)
      for (int k = 1; k < nzc-1; k++) {
        Bxt = Bxc[i][j][k];
        Byt = Byc[i][j][k];
        Bzt = Bzc[i][j][k];
        localBenergy += .5*(Bxt*Bxt + Byt*Byt + Bzt*Bzt)/(FourPI*invVOLc[i][j][k]);
      }



  MPI_Allreduce(&localBenergy, &totalBenergy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalBenergy);
}

/*! get the external magnetic field energy */
double EMfields3D::getBextenergy(void) {
  double localBenergy = 0.0;
  double totalBenergy = 0.0;
  double Bxt = 0.0;
  double Byt = 0.0;
  double Bzt = 0.0;

  //for (int i = 1; i < nxn-2; i++)
  //  for (int j = 1; j < nyn-2; j++)
  //    for (int k = 1; k < nzn-2; k++) {
  //      Bxt = Bx_ext[i][j][k];
  //      Byt = By_ext[i][j][k];
  //      Bzt = Bz_ext[i][j][k];
  //      localBenergy += .5*(Bxt*Bxt + Byt*Byt + Bzt*Bzt)/(FourPI*invVOLn[i][j][k]);
  //    }

  for (int i = 1; i < nxc-1; i++)
    for (int j = 1; j < nyc-1; j++)
      for (int k = 1; k < nzc-1; k++) {
        Bxt = Bxc_ext[i][j][k];
        Byt = Byc_ext[i][j][k];
        Bzt = Bzc_ext[i][j][k];
        localBenergy += .5*(Bxt*Bxt + Byt*Byt + Bzt*Bzt)/(FourPI*invVOLc[i][j][k]);
      }



  MPI_Allreduce(&localBenergy, &totalBenergy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalBenergy);
}

/*! get the electric field energy damped*/
double EMfields3D::getEenergyRemoved(bool save) {
 
  double lE = 0;
  if (damping != 0) {
  
    for (int i = 1; i < nxn-2; i++)
      for (int j = 1; j < nyn-2; j++)
        for (int k = 1; k < nzn-2; k++) {
          //lE += Lambda[i][j][k]*(Ex[i][j][k] * Ex[i][j][k] + Ey[i][j][k] * Ey[i][j][k] + Ez[i][j][k] * Ez[i][j][k]) / (FourPI*invVOLn[i][j][k]);
          lE += 2*Lambda[i][j][k]*(Exth[i][j][k] * Exth[i][j][k] + Eyth[i][j][k] * Eyth[i][j][k] + Ezth[i][j][k] * Ezth[i][j][k]) / (FourPI*invVOLn[i][j][k]);
        }
    if (save) {
      EenergyRemoved += lE;
  
      double localEenergy = EenergyRemoved;
      double totalEenergy = 0.0;
  
      MPI_Allreduce(&localEenergy, &totalEenergy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      return (totalEenergy);
    } else {
      double localEenergy = lE;
      double totalEenergy = 0.0;
  
      MPI_Allreduce(&localEenergy, &totalEenergy, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      return (totalEenergy);
  
    }
  } else  
    return 0.0;

}


void EMfields3D::computeRhotilde(VirtualTopology3D * vct, Collective *col, Grid* grid, int is)
{
  // IMPORTANT: rhons has to have the desired value of the density
    cout << "*** RHO CALCULATION ***" << endl;

  int dim = (nxn - 2) * (nyn - 2) * (nzn - 2);
  double *xkrylov = new double[dim];  
  double *bkrylov = new double[dim];  

  // set to zero all the stuff 
  eqValue(0.0, xkrylov, dim);
  eqValue(0.0, bkrylov, dim);

  // prepare the source 
  int ind = 0;
  for (int i = 1; i < nxn-1; i++)
    for (int j = 1; j < nyn-1; j++)
      for (int k = 1; k < nzn-1; k++, ind++) {
        bkrylov[ind] = rhons[is][i][j][k]/grid->getInvVOLn(i,j,k);
        xkrylov[ind] = rhons[is][i][j][k]/grid->getInvVOLn(i,j,k);
      }
  // solver
  GMRES(&Field::RhoImage, xkrylov, dim, bkrylov, 20, 200, 1e-16, grid, vct, col, this);

  ind = 0;
  for (int i = 1; i < nxn-1; i++)
    for (int j = 1; j < nyn-1; j++)
      for (int k = 1; k < nzn-1; k++, ind++) {
        rhotilde[is][i][j][j] = xkrylov[ind];
      }
  delete [] xkrylov;
  delete [] bkrylov;
}

void EMfields3D::RhoImage(double *im, double *vector, Grid * grid, VirtualTopology3D * vct, Collective *col) {
  int dim = (nxn - 2) * (nyn - 2) * (nzn - 2);
  eqValue(0.0, im, dim);
  // move from krylov space to physical space: E -> vect   B -> temp
  int ind = 0;
  for (int i = 1; i < nxn-1; i++)
    for (int j = 1; j < nyn-1; j++)
      for (int k = 1; k < nzn-1; k++, ind++) {
        tempX[i][j][k] = vector[ind];
      }

  communicateNodeBC(nxn, nyn, nzn, tempX, 2, 2, 2, 2, 2, 2, vct);

  for (int i=1; i<nxn-1; i++) 
    for (int j=1; j<nyn-1; j++) 
      for (int k=1; k<nzn-1; k++) {
        double MEx, MEy, MEz;
        double VrhoM = productMassEV(tempX, i, j, k, grid);
        tempY[i][j][k] = VrhoM;
      }

  ind = 0;
  for (int i = 1; i < nxn-1; i++)
    for (int j = 1; j < nyn-1; j++)
      for (int k = 1; k < nzn-1; k++, ind++) {
        im[ind] = tempY[i][j][k];
      }

}

/*! Print info about electromagnetic field */
void EMfields3D::print(void) const {
}

/*! destructor: deallocate arrays */
EMfields3D::~EMfields3D() {
  // nodes
  delArr3(Ex, nxn, nyn);
  delArr3(Ey, nxn, nyn);
  delArr3(Ez, nxn, nyn);
  delArr3(Ex_poisson, nxn, nyn);
  delArr3(Ey_poisson, nxn, nyn);
  delArr3(Ez_poisson, nxn, nyn);
  delArr3(Exth, nxn, nyn);
  delArr3(Eyth, nxn, nyn);
  delArr3(Ezth, nxn, nyn);
  delArr3(Bxn, nxn, nyn);
  delArr3(Byn, nxn, nyn);
  delArr3(Bzn, nxn, nyn);
  delArr3(rhon, nxn, nyn);
  delArr3(rhon_average, nxn, nyn);
  delArr3(rhon_old, nxn, nyn);
  delArr3(rhon_inj, nxn, nyn);
  delArr3(Jxh, nxn, nyn);
  delArr3(Jyh, nxn, nyn);
  delArr3(Jzh, nxn, nyn);
  delArr4(Jxs, nxn, nyn, nzn);
  delArr4(Jys, nxn, nyn, nzn);
  delArr4(Jzs, nxn, nyn, nzn);
  delArr4(EFxs, nxn, nyn, nzn);
  delArr4(EFys, nxn, nyn, nzn);
  delArr4(EFzs, nxn, nyn, nzn);
  if (SaveHeatFluxTensor) {
    delArr4(Qxxxs, nxn, nyn, nzn);
    delArr4(Qxxys, nxn, nyn, nzn);
    delArr4(Qxyys, nxn, nyn, nzn);
    delArr4(Qxzzs, nxn, nyn, nzn);
    delArr4(Qyyys, nxn, nyn, nzn);
    delArr4(Qyzzs, nxn, nyn, nzn);
    delArr4(Qzzzs, nxn, nyn, nzn);
    delArr4(Qxyzs, nxn, nyn, nzn);
    delArr4(Qxxzs, nxn, nyn, nzn);
    delArr4(Qyyzs, nxn, nyn, nzn);
  }
  delArr4(Mxx, NE_MASS, nxn, nyn);
  delArr4(Mxy, NE_MASS, nxn, nyn);
  delArr4(Mxz, NE_MASS, nxn, nyn);
  delArr4(Myx, NE_MASS, nxn, nyn);
  delArr4(Myy, NE_MASS, nxn, nyn);
  delArr4(Myz, NE_MASS, nxn, nyn);
  delArr4(Mzx, NE_MASS, nxn, nyn);
  delArr4(Mzy, NE_MASS, nxn, nyn);
  delArr4(Mzz, NE_MASS, nxn, nyn);
  // nodes and species
  delArr4(rhons, ns, nxn, nyn);
  delArr4(rhotilde, ns, nxn, nyn);
  delArr3(divE, nxn, nyn);
  delArr3(divB, nxn, nyn);
  delArr4(Nns, ns, nxn, nyn);
  // central points
  delArr3(Bxc, nxc, nyc);
  delArr3(Byc, nxc, nyc);
  delArr3(Bzc, nxc, nyc);
  delArr3(rhoc, nxc, nyc);
  delArr4(Qrem, ns, nxc, nyc);
  delArr3(Phic, nxc, nyc);
  delArr3(phiGauss, nxc, nyc);
  delArr3(gaussRhs, nxc, nyc);
  delArr3(rhoeGauss, nxn, nyn);
  // various stuff needs to be deallocated too
  delArr3(tempXC, nxc, nyc);
  delArr3(tempYC, nxc, nyc);
  delArr3(tempZC, nxc, nyc);
  delArr3(tempXN, nxn, nyn);
  delArr3(tempYN, nxn, nyn);
  delArr3(tempZN, nxn, nyn);
  delArr3(tempC, nxc, nyc);
  delArr3(tempX, nxn, nyn);
  delArr3(tempY, nxn, nyn);
  delArr3(tempZ, nxn, nyn);
  delArr3(temp2X, nxn, nyn);
  delArr3(temp2Y, nxn, nyn);
  delArr3(temp2Z, nxn, nyn);
  delArr3(temp3X, nxn, nyn);
  delArr3(temp3Y, nxn, nyn);
  delArr3(temp3Z, nxn, nyn);
  delArr3(imageX, nxn, nyn);
  delArr3(imageY, nxn, nyn);
  delArr3(imageZ, nxn, nyn);
  delArr3(vectX, nxn, nyn);
  delArr3(vectY, nxn, nyn);
  delArr3(vectZ, nxn, nyn);
  delArr3(Bx_ext, nxn, nyn);
  delArr3(By_ext, nxn, nyn);
  delArr3(Bz_ext, nxn, nyn);
  delArr3(Ex_ext, nxn, nyn);
  delArr3(Ey_ext, nxn, nyn);
  delArr3(Ez_ext, nxn, nyn);
  delArr2(aaFourier, 6);
  delArr2(daaF, 6);
}


/*! get Vthx source state at physical location (X,Y,Z) */
double EMfields3D::getVthxs_rs(Grid *grid, double x, double y, double z, int is) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;


        const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
        const double small = 1e-10*qom[is] / fabs(qom[is]);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;

          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;


          Lamp =  weight000 * ((pXXsn_rs[is][ix][iy][iz]             ) / (rhons_rs[is][ix][iy][iz] + small) - pow(Jxs_rs[is][ix][iy][iz]/(rhons_rs[is][ix][iy][iz] + small),2));
          Lamp += weight001 * ((pXXsn_rs[is][ix][iy][iz - 1]         ) / (rhons_rs[is][ix][iy][iz - 1] + small) - pow(Jxs_rs[is][ix][iy][iz - 1]/(rhons_rs[is][ix][iy][iz - 1] + small),2));
          Lamp += weight010 * ((pXXsn_rs[is][ix][iy - 1][iz]         ) / (rhons_rs[is][ix][iy - 1][iz] + small) - pow(Jxs_rs[is][ix][iy - 1][iz]/(rhons_rs[is][ix][iy - 1][iz] + small),2));
          Lamp += weight011 * ((pXXsn_rs[is][ix][iy - 1][iz - 1]     ) / (rhons_rs[is][ix][iy - 1][iz -1] + small) - pow(Jxs_rs[is][ix][iy - 1][iz -1]/(rhons_rs[is][ix][iy - 1][iz -1] + small),2));
          Lamp += weight100 * ((pXXsn_rs[is][ix - 1][iy][iz]         ) / (rhons_rs[is][ix - 1][iy][iz] + small) - pow(Jxs_rs[is][ix - 1][iy][iz]/(rhons_rs[is][ix - 1][iy][iz] + small),2));
          Lamp += weight101 * ((pXXsn_rs[is][ix - 1][iy][iz - 1]     ) / (rhons_rs[is][ix - 1][iy][iz - 1] + small) - pow(Jxs_rs[is][ix - 1][iy][iz - 1]/(rhons_rs[is][ix - 1][iy][iz - 1] + small),2));
          Lamp += weight110 * ((pXXsn_rs[is][ix - 1][iy - 1][iz]     ) / (rhons_rs[is][ix - 1][iy - 1][iz] + small) - pow(Jxs_rs[is][ix - 1][iy - 1][iz]/(rhons_rs[is][ix - 1][iy - 1][iz] + small),2));
          Lamp += weight111 * ((pXXsn_rs[is][ix - 1][iy - 1][iz - 1] ) / (rhons_rs[is][ix - 1][iy - 1][iz - 1] + small) - pow(Jxs_rs[is][ix - 1][iy - 1][iz - 1]/(rhons_rs[is][ix - 1][iy - 1][iz - 1] + small),2));

   return(Lamp);
}

/*! get Vthy source state at physical location (X,Y,Z) */
double EMfields3D::getVthys_rs(Grid *grid, double x, double y, double z, int is) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;


        const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
        const double small = 1e-10*qom[is] / fabs(qom[is]);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;

          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;


          Lamp =  weight000 * ((pYYsn_rs[is][ix][iy][iz]             ) / (rhons_rs[is][ix][iy][iz] + small)       - pow(Jys_rs[is][ix][iy][iz]/(rhons_rs[is][ix][iy][iz] + small),2));
          Lamp += weight001 * ((pYYsn_rs[is][ix][iy][iz - 1]         ) / (rhons_rs[is][ix][iy][iz - 1] + small)     - pow(Jys_rs[is][ix][iy][iz - 1]/(rhons_rs[is][ix][iy][iz - 1] + small),2));
          Lamp += weight010 * ((pYYsn_rs[is][ix][iy - 1][iz]         ) / (rhons_rs[is][ix][iy - 1][iz] + small)     - pow(Jys_rs[is][ix][iy - 1][iz]/(rhons_rs[is][ix][iy - 1][iz] + small),2));
          Lamp += weight011 * ((pYYsn_rs[is][ix][iy - 1][iz - 1]     ) / (rhons_rs[is][ix][iy - 1][iz -1] + small)  - pow(Jys_rs[is][ix][iy - 1][iz -1]/(rhons_rs[is][ix][iy - 1][iz -1] + small),2));
          Lamp += weight100 * ((pYYsn_rs[is][ix - 1][iy][iz]         ) / (rhons_rs[is][ix - 1][iy][iz] + small)     - pow(Jys_rs[is][ix - 1][iy][iz]/(rhons_rs[is][ix - 1][iy][iz] + small),2));
          Lamp += weight101 * ((pYYsn_rs[is][ix - 1][iy][iz - 1]     ) / (rhons_rs[is][ix - 1][iy][iz - 1] + small)   - pow(Jys_rs[is][ix - 1][iy][iz - 1]/(rhons_rs[is][ix - 1][iy][iz - 1] + small),2));
          Lamp += weight110 * ((pYYsn_rs[is][ix - 1][iy - 1][iz]     ) / (rhons_rs[is][ix - 1][iy - 1][iz] + small)   - pow(Jys_rs[is][ix - 1][iy - 1][iz]/(rhons_rs[is][ix - 1][iy - 1][iz] + small),2));
          Lamp += weight111 * ((pYYsn_rs[is][ix - 1][iy - 1][iz - 1] ) / (rhons_rs[is][ix - 1][iy - 1][iz - 1] + small) - pow(Jys_rs[is][ix - 1][iy - 1][iz - 1]/(rhons_rs[is][ix - 1][iy - 1][iz - 1] + small),2));

   return(Lamp);
}

/*! get Vthy source state at physical location (X,Y,Z) */
double EMfields3D::getVthzs_rs(Grid *grid, double x, double y, double z, int is) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;


        const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
        const double small = 1e-10*qom[is] / fabs(qom[is]);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;

          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;


          Lamp =  weight000 * ((pZZsn_rs[is][ix][iy][iz]             ) / (rhons_rs[is][ix][iy][iz] + small)       - pow(Jzs_rs[is][ix][iy][iz]/(rhons_rs[is][ix][iy][iz] + small),2));
          Lamp += weight001 * ((pZZsn_rs[is][ix][iy][iz - 1]         ) / (rhons_rs[is][ix][iy][iz - 1] + small)     - pow(Jzs_rs[is][ix][iy][iz - 1]/(rhons_rs[is][ix][iy][iz - 1] + small),2));
          Lamp += weight010 * ((pZZsn_rs[is][ix][iy - 1][iz]         ) / (rhons_rs[is][ix][iy - 1][iz] + small)     - pow(Jzs_rs[is][ix][iy - 1][iz]/(rhons_rs[is][ix][iy - 1][iz] + small),2));
          Lamp += weight011 * ((pZZsn_rs[is][ix][iy - 1][iz - 1]     ) / (rhons_rs[is][ix][iy - 1][iz -1] + small)  - pow(Jzs_rs[is][ix][iy - 1][iz -1]/(rhons_rs[is][ix][iy - 1][iz -1] + small),2));
          Lamp += weight100 * ((pZZsn_rs[is][ix - 1][iy][iz]         ) / (rhons_rs[is][ix - 1][iy][iz] + small)     - pow(Jzs_rs[is][ix - 1][iy][iz]/(rhons_rs[is][ix - 1][iy][iz] + small),2));
          Lamp += weight101 * ((pZZsn_rs[is][ix - 1][iy][iz - 1]     ) / (rhons_rs[is][ix - 1][iy][iz - 1] + small)   - pow(Jzs_rs[is][ix - 1][iy][iz - 1]/(rhons_rs[is][ix - 1][iy][iz - 1] + small),2));
          Lamp += weight110 * ((pZZsn_rs[is][ix - 1][iy - 1][iz]     ) / (rhons_rs[is][ix - 1][iy - 1][iz] + small)   - pow(Jzs_rs[is][ix - 1][iy - 1][iz]/(rhons_rs[is][ix - 1][iy - 1][iz] + small),2));
          Lamp += weight111 * ((pZZsn_rs[is][ix - 1][iy - 1][iz - 1] ) / (rhons_rs[is][ix - 1][iy - 1][iz - 1] + small) - pow(Jzs_rs[is][ix - 1][iy - 1][iz - 1]/(rhons_rs[is][ix - 1][iy - 1][iz - 1] + small),2));

   return(Lamp);
}

/* Temperature (vx*vx) of cell (i,j,k) */
double EMfields3D::getTx_rs(int i, int j, int k, int is)
{

  double T000 = 0.0;
    double T100 = 0.0;
    double T010 = 0.0;
    double T001 = 0.0;
    double T110 = 0.0;
    double T101 = 0.0;
    double T011 = 0.0;
    double T111 = 0.0;


    if (rhons_rs[is][i][j][k] !=0.0)
      T000 =  pXXsn_rs[is][i][j][k]/ rhons_rs[is][i][j][k]  - pow(Jxs_rs[is][i][j][k]/rhons_rs[is][i][j][k],2);

    if (rhons_rs[is][i+1][j][k] !=0.0)
      T100 =  pXXsn_rs[is][i+1][j][k]/ rhons_rs[is][i+1][j][k]  - pow(Jxs_rs[is][i+1][j][k]/rhons_rs[is][i+1][j][k],2);

    if (rhons_rs[is][i][j+1][k] !=0.0)
      T010 =  pXXsn_rs[is][i][j+1][k]/ rhons_rs[is][i][j+1][k]  - pow(Jxs_rs[is][i][j+1][k]/rhons_rs[is][i][j+1][k],2);

    if (rhons_rs[is][i][j][k+1] !=0.0)
      T001 =  pXXsn_rs[is][i][j][k+1]/ rhons_rs[is][i][j][k+1] - pow(Jxs_rs[is][i][j][k+1]/rhons_rs[is][i][j][k+1],2);

    if (rhons_rs[is][i+1][j+1][k] !=0.0)
      T110 =  pXXsn_rs[is][i+1][j+1][k]/ rhons_rs[is][i+1][j+1][k] - pow(Jxs_rs[is][i+1][j+1][k]/rhons_rs[is][i+1][j+1][k],2);

    if (rhons_rs[is][i+1][j][k+1] !=0.0)
      T101 =  pXXsn_rs[is][i+1][j][k+1]/ rhons_rs[is][i+1][j][k+1] - pow(Jxs_rs[is][i+1][j][k+1]/rhons_rs[is][i+1][j][k+1],2);

    if (rhons_rs[is][i][j+1][k+1] !=0.0)
      T011 =  pXXsn_rs[is][i][j+1][k+1]/ rhons_rs[is][i][j+1][k+1] - pow(Jxs_rs[is][i][j+1][k+1]/rhons_rs[is][i][j+1][k+1],2);

    if (rhons_rs[is][i+1][j+1][k+1] !=0.0)
      T111 =  pXXsn_rs[is][i+1][j+1][k+1]/ rhons_rs[is][i+1][j+1][k+1] - pow(Jxs_rs[is][i+1][j+1][k+1]/rhons_rs[is][i+1][j+1][k+1],2);


double T = 0.125*(T000 + T100 + T010 + T001 + T110 + T101 + T011 +T111);
//  double p =  0.125*(pXXsn_rs[is][i][j][k]     +
//                pXXsn_rs[is][i + 1][j][k] +
//          pXXsn_rs[is][i][j + 1][k] +
//          pXXsn_rs[is][i][j][k + 1] +
//          pXXsn_rs[is][i + 1][j + 1][k] +
//          pXXsn_rs[is][i + 1][j][k + 1] +
//          pXXsn_rs[is][i][j + 1][k + 1] +
//          pXXsn_rs[is][i + 1][j + 1][k + 1]);
//  if (case_run == "GEM" )
//    return pow(u0[is],2.0)+pow(uth[is],2.0);
//  else
    return T;

}

/* Temperature (vy*vy) of cell (i,j,k) */
double EMfields3D::getTy_rs(int i, int j, int k, int is)
{

  double T000 = 0.0;
  double T100 = 0.0;
  double T010 = 0.0;
  double T001 = 0.0;
  double T110 = 0.0;
  double T101 = 0.0;
  double T011 = 0.0;
  double T111 = 0.0;


  if (rhons_rs[is][i][j][k] !=0.0)
    T000 =  pYYsn_rs[is][i][j][k]/ rhons_rs[is][i][j][k]  - pow(Jys_rs[is][i][j][k]/rhons_rs[is][i][j][k],2);

  if (rhons_rs[is][i+1][j][k] !=0.0)
    T100 =  pYYsn_rs[is][i+1][j][k]/ rhons_rs[is][i+1][j][k]  - pow(Jys_rs[is][i+1][j][k]/rhons_rs[is][i+1][j][k],2);

  if (rhons_rs[is][i][j+1][k] !=0.0)
    T010 =  pYYsn_rs[is][i][j+1][k]/ rhons_rs[is][i][j+1][k]  - pow(Jys_rs[is][i][j+1][k]/rhons_rs[is][i][j+1][k],2);

  if (rhons_rs[is][i][j][k+1] !=0.0)
    T001 =  pYYsn_rs[is][i][j][k+1]/ rhons_rs[is][i][j][k+1] - pow(Jys_rs[is][i][j][k+1]/rhons_rs[is][i][j][k+1],2);

  if (rhons_rs[is][i+1][j+1][k] !=0.0)
    T110 =  pYYsn_rs[is][i+1][j+1][k]/ rhons_rs[is][i+1][j+1][k] - pow(Jys_rs[is][i+1][j+1][k]/rhons_rs[is][i+1][j+1][k],2);

  if (rhons_rs[is][i+1][j][k+1] !=0.0)
    T101 =  pYYsn_rs[is][i+1][j][k+1]/ rhons_rs[is][i+1][j][k+1] - pow(Jys_rs[is][i+1][j][k+1]/rhons_rs[is][i+1][j][k+1],2);

  if (rhons_rs[is][i][j+1][k+1] !=0.0)
    T011 =  pYYsn_rs[is][i][j+1][k+1]/ rhons_rs[is][i][j+1][k+1] - pow(Jys_rs[is][i][j+1][k+1]/rhons_rs[is][i][j+1][k+1],2);

  if (rhons_rs[is][i+1][j+1][k+1] !=0.0)
    T111 =  pYYsn_rs[is][i+1][j+1][k+1]/ rhons_rs[is][i+1][j+1][k+1] - pow(Jys_rs[is][i+1][j+1][k+1]/rhons_rs[is][i+1][j+1][k+1],2);

  double T = 0.125*(T000 + T100 + T010 + T001 + T110 + T101 + T011 +T111);

//  double p =  0.125*(pYYsn_rs[is][i][j][k]     +
//      pYYsn_rs[is][i + 1][j][k] +
//      pYYsn_rs[is][i][j + 1][k] +
//      pYYsn_rs[is][i][j][k + 1] +
//      pYYsn_rs[is][i + 1][j + 1][k] +
//      pYYsn_rs[is][i + 1][j][k + 1] +
//      pYYsn_rs[is][i][j + 1][k + 1] +
//      pYYsn_rs[is][i + 1][j + 1][k + 1]);

//  if (case_run == "GEM" )
//    return pow(v0[is],2.0)+pow(vth[is],2.0);
//  else
    return T;
}

/* Temperature (vz*vz) of cell (i,j,k) */
double EMfields3D::getTz_rs(int i, int j, int k, int is)
{
  double T000 = 0.0;
  double T100 = 0.0;
  double T010 = 0.0;
  double T001 = 0.0;
  double T110 = 0.0;
  double T101 = 0.0;
  double T011 = 0.0;
  double T111 = 0.0;


  if (rhons_rs[is][i][j][k] !=0.0)
    T000 =  pZZsn_rs[is][i][j][k]/ rhons_rs[is][i][j][k]  - pow(Jzs_rs[is][i][j][k]/rhons_rs[is][i][j][k],2);

  if (rhons_rs[is][i+1][j][k] !=0.0)
    T100 =  pZZsn_rs[is][i+1][j][k]/ rhons_rs[is][i+1][j][k]  - pow(Jzs_rs[is][i+1][j][k]/rhons_rs[is][i+1][j][k],2);

  if (rhons_rs[is][i][j+1][k] !=0.0)
    T010 =  pZZsn_rs[is][i][j+1][k]/ rhons_rs[is][i][j+1][k]  - pow(Jzs_rs[is][i][j+1][k]/rhons_rs[is][i][j+1][k],2);

  if (rhons_rs[is][i][j][k+1] !=0.0)
    T001 =  pZZsn_rs[is][i][j][k+1]/ rhons_rs[is][i][j][k+1] - pow(Jzs_rs[is][i][j][k+1]/rhons_rs[is][i][j][k+1],2);

  if (rhons_rs[is][i+1][j+1][k] !=0.0)
    T110 =  pZZsn_rs[is][i+1][j+1][k]/ rhons_rs[is][i+1][j+1][k] - pow(Jzs_rs[is][i+1][j+1][k]/rhons_rs[is][i+1][j+1][k],2);

  if (rhons_rs[is][i+1][j][k+1] !=0.0)
    T101 =  pZZsn_rs[is][i+1][j][k+1]/ rhons_rs[is][i+1][j][k+1] - pow(Jzs_rs[is][i+1][j][k+1]/rhons_rs[is][i+1][j][k+1],2);

  if (rhons_rs[is][i][j+1][k+1] !=0.0)
    T011 =  pZZsn_rs[is][i][j+1][k+1]/ rhons_rs[is][i][j+1][k+1] - pow(Jzs_rs[is][i][j+1][k+1]/rhons_rs[is][i][j+1][k+1],2);

  if (rhons_rs[is][i+1][j+1][k+1] !=0.0)
    T111 =  pZZsn_rs[is][i+1][j+1][k+1]/ rhons_rs[is][i+1][j+1][k+1] - pow(Jzs_rs[is][i+1][j+1][k+1]/rhons_rs[is][i+1][j+1][k+1],2);

  double T = 0.125*(T000 + T100 + T010 + T001 + T110 + T101 + T011 +T111);

//  double p =  0.125*(pZZsn_rs[is][i][j][k]     +
//      pZZsn_rs[is][i + 1][j][k] +
//      pZZsn_rs[is][i][j + 1][k] +
//      pZZsn_rs[is][i][j][k + 1] +
//      pZZsn_rs[is][i + 1][j + 1][k] +
//      pZZsn_rs[is][i + 1][j][k + 1] +
//      pZZsn_rs[is][i][j + 1][k + 1] +
//      pZZsn_rs[is][i + 1][j + 1][k + 1]);
  //
//  if (case_run == "GEM" )
//    return pow(w0[is],2.0)+pow(wth[is],2.0);
//  else
    return T;
}

void EMfields3D::PoyntingFluxTest()
{

}

void EMfields3D::updateLagrangianFrame(VirtualTopology3D * vct, Collective *col)
{
//  int i0, i1, j0, j1, k0, k1;
//
//  double xn = u_bulk*dt;
//  double yn = v_bulk*dt;
//  double zn = w_bulk*dt;
// 
//  if (u_bulk >= 0) {
//    i0 = 0;
//    i1 = 1;
//  } else {
//    i0 = -1;
//    i1 = 0;
//    xn += dx;
//  }
//
//  if (v_bulk >= 0) {
//    j0 = 0;
//    j1 = 1;
//  } else {
//    j0 = -1;
//    j1 = 0;
//    yn += dy;
//  }
//
//  if (w_bulk >= 0) {
//    k0 = 0;
//    k1 = 1;
//  } else {
//    k0 = -1;
//    k1 = 0;
//    zn += dz;
//  }
//
//  xn /= dx;
//  yn /= dy;
//  zn /= dz;
//
//  double weight[2][2][2];
//  double xi[2], eta[2], zeta[2];
//  xi[0]   = xn;
//  eta[0]  = yn;
//  zeta[0] = zn;
//  xi[1]   = 1 - xn;
//  eta[1]  = 1 - yn;
//  zeta[1] = 1 - zn;
//
///*
//  for (int k=0; k<nzn; k++) 
//    for (int j=0; j<nyn; j++) 
//      for (int i=0; i<nxn; i++) {
//        double x = i*dx;
//        double y = j*dy;
//        double z = k*dz;
//        Ex[i][j][k] = cos(0.5*x) + 1.0/(y +1);
//        Ey[i][j][k] = 1.0/(y +1);
//        Ez[i][j][k] = 1.0/(z +1);
//  }
//  printf("weights: %g %g    -    %g %g    -     %g %g \n",xi[0], xi[1], eta[0], eta[1], zeta[0], zeta[1]);
//*/
//
//  for (int i=1; i<nxn-1; i++) 
//    for (int j=1; j<nyn-1; j++) 
//      for (int k=1; k<nzn-1; k++) {
//        tempX[i][j][k] = xi[0]*eta[0]*zeta[0]*Ex[i+i1][j+j1][k+k1] 
//                       + xi[1]*eta[0]*zeta[0]*Ex[i+i0][j+j1][k+k1]
//                       + xi[0]*eta[1]*zeta[0]*Ex[i+i1][j+j0][k+k1] 
//                       + xi[1]*eta[1]*zeta[0]*Ex[i+i0][j+j0][k+k1]
//                       + xi[0]*eta[0]*zeta[1]*Ex[i+i1][j+j1][k+k0] 
//                       + xi[1]*eta[0]*zeta[1]*Ex[i+i0][j+j1][k+k0]
//                       + xi[0]*eta[1]*zeta[1]*Ex[i+i1][j+j0][k+k0] 
//                       + xi[1]*eta[1]*zeta[1]*Ex[i+i0][j+j0][k+k0];
//
//        tempY[i][j][k] = xi[0]*eta[0]*zeta[0]*Ey[i+i1][j+j1][k+k1] 
//                       + xi[1]*eta[0]*zeta[0]*Ey[i+i0][j+j1][k+k1]
//                       + xi[0]*eta[1]*zeta[0]*Ey[i+i1][j+j0][k+k1] 
//                       + xi[1]*eta[1]*zeta[0]*Ey[i+i0][j+j0][k+k1]
//                       + xi[0]*eta[0]*zeta[1]*Ey[i+i1][j+j1][k+k0] 
//                       + xi[1]*eta[0]*zeta[1]*Ey[i+i0][j+j1][k+k0]
//                       + xi[0]*eta[1]*zeta[1]*Ey[i+i1][j+j0][k+k0] 
//                       + xi[1]*eta[1]*zeta[1]*Ey[i+i0][j+j0][k+k0];
//
//        tempZ[i][j][k] = xi[0]*eta[0]*zeta[0]*Ez[i+i1][j+j1][k+k1] 
//                       + xi[1]*eta[0]*zeta[0]*Ez[i+i0][j+j1][k+k1]
//                       + xi[0]*eta[1]*zeta[0]*Ez[i+i1][j+j0][k+k1] 
//                       + xi[1]*eta[1]*zeta[0]*Ez[i+i0][j+j0][k+k1]
//                       + xi[0]*eta[0]*zeta[1]*Ez[i+i1][j+j1][k+k0] 
//                       + xi[1]*eta[0]*zeta[1]*Ez[i+i0][j+j1][k+k0]
//                       + xi[0]*eta[1]*zeta[1]*Ez[i+i1][j+j0][k+k0] 
//                       + xi[1]*eta[1]*zeta[1]*Ez[i+i0][j+j0][k+k0];
//
//        temp2X[i][j][k] = xi[0]*eta[0]*zeta[0]*Bxn[i+i1][j+j1][k+k1] 
//                        + xi[1]*eta[0]*zeta[0]*Bxn[i+i0][j+j1][k+k1]
//                        + xi[0]*eta[1]*zeta[0]*Bxn[i+i1][j+j0][k+k1] 
//                        + xi[1]*eta[1]*zeta[0]*Bxn[i+i0][j+j0][k+k1]
//                        + xi[0]*eta[0]*zeta[1]*Bxn[i+i1][j+j1][k+k0] 
//                        + xi[1]*eta[0]*zeta[1]*Bxn[i+i0][j+j1][k+k0]
//                        + xi[0]*eta[1]*zeta[1]*Bxn[i+i1][j+j0][k+k0] 
//                        + xi[1]*eta[1]*zeta[1]*Bxn[i+i0][j+j0][k+k0];
//
//        temp2Y[i][j][k] = xi[0]*eta[0]*zeta[0]*Byn[i+i1][j+j1][k+k1] 
//                        + xi[1]*eta[0]*zeta[0]*Byn[i+i0][j+j1][k+k1]
//                        + xi[0]*eta[1]*zeta[0]*Byn[i+i1][j+j0][k+k1] 
//                        + xi[1]*eta[1]*zeta[0]*Byn[i+i0][j+j0][k+k1]
//                        + xi[0]*eta[0]*zeta[1]*Byn[i+i1][j+j1][k+k0] 
//                        + xi[1]*eta[0]*zeta[1]*Byn[i+i0][j+j1][k+k0]
//                        + xi[0]*eta[1]*zeta[1]*Byn[i+i1][j+j0][k+k0] 
//                        + xi[1]*eta[1]*zeta[1]*Byn[i+i0][j+j0][k+k0];
//
//        temp2Z[i][j][k] = xi[0]*eta[0]*zeta[0]*Bzn[i+i1][j+j1][k+k1] 
//                        + xi[1]*eta[0]*zeta[0]*Bzn[i+i0][j+j1][k+k1]
//                        + xi[0]*eta[1]*zeta[0]*Bzn[i+i1][j+j0][k+k1] 
//                        + xi[1]*eta[1]*zeta[0]*Bzn[i+i0][j+j0][k+k1]
//                        + xi[0]*eta[0]*zeta[1]*Bzn[i+i1][j+j1][k+k0] 
//                        + xi[1]*eta[0]*zeta[1]*Bzn[i+i0][j+j1][k+k0]
//                        + xi[0]*eta[1]*zeta[1]*Bzn[i+i1][j+j0][k+k0] 
//                        + xi[1]*eta[1]*zeta[1]*Bzn[i+i0][j+j0][k+k0];
//
//  
//      }
//
//  communicateNodeBC(nxn, nyn, nzn, tempX, col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
//  communicateNodeBC(nxn, nyn, nzn, tempY, col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
//  communicateNodeBC(nxn, nyn, nzn, tempZ, col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);
//  communicateNodeBC(nxn, nyn, nzn, temp2X, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
//  communicateNodeBC(nxn, nyn, nzn, temp2Y, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
//  communicateNodeBC(nxn, nyn, nzn, temp2Z, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
//
//  for (int k=0; k<nzn; k++) 
//    for (int j=0; j<nyn; j++) 
//      for (int i=0; i<nxn; i++) {
//        Ex[i][j][k] = tempX[i][j][k];
//        Ey[i][j][k] = tempY[i][j][k];
//        Ez[i][j][k] = tempZ[i][j][k];
//        Bxn[i][j][k] = temp2X[i][j][k];
//        Byn[i][j][k] = temp2Y[i][j][k];
//        Bzn[i][j][k] = temp2Z[i][j][k];
//      }
//
//#ifdef DEBUG_LAGRANGIAN
//  FILE* fd1 = fopen("original.txt","w");
//  for (int k=1; k<nzn-1; k++) {
//    for (int j=1; j<nyn-1; j++) {
//      for (int i=1; i<nxn-1; i++) {
//        double x = i*dx;
//        double y = j*dy;
//        double z = k*dz;
//        fprintf(fd1,"%.3f %.3f %.3f %13.6e %13.6e %13.6e\n",x,y,z,Ex[i][j][k], Ey[i][j][k], Ez[i][j][k]);
//      }
//    }
//    fprintf(fd1,"\n\n\n");
//  }
//  fclose(fd1);
//
//
//  FILE* fd2 = fopen("shifted.txt","w");
//  for (int k=1; k<nzn-1; k++) {
//    for (int j=1; j<nyn-1; j++) {
//      for (int i=1; i<nxn-1; i++) {
//        double x = i*dx + u_bulk*dt;
//        double y = j*dy + v_bulk*dt;
//        double z = k*dz + w_bulk*dt;
//        fprintf(fd2,"%.3f %.3f %.3f %13.6e %13.6e %13.6e\n",x,y,z,tempX[i][j][k], tempY[i][j][k], tempZ[i][j][k]);
//      }
//    }
//    fprintf(fd2,"\n\n\n");
//  }
//  fclose(fd2);
//  getchar();
//#endif
}


/*! Compute the external electric and magnetic field in the lagrangian frame */
void EMfields3D::setLagrangianFrame(VirtualTopology3D * vct, Grid* grid, Collective *col, bool mode)
{
  double tmpEx, tmpEy, tmpEz, tmpBx, tmpBy, tmpBz;
  double vx, vy, vz; 
  double c = col->getC();
  double c2 = c*c;

  if (mode) {
    vx = u_bulk;
    vy = v_bulk;
    vz = w_bulk;
  } else {
    vx = -u_bulk;
    vy = -v_bulk;
    vz = -w_bulk;
  }

  for (int k=0; k<nzn; k++) 
    for (int j=0; j<nyn; j++) 
      for (int i=0; i<nxn; i++) {
        // External fields -> v_bulk
        tmpEx = Ex_ext[i][j][k];
        tmpEy = Ey_ext[i][j][k];
        tmpEz = Ez_ext[i][j][k];
        tmpBx = Bx_ext[i][j][k];
        tmpBy = By_ext[i][j][k];
        tmpBz = Bz_ext[i][j][k];

        Ex_ext[i][j][k] = tmpEx + (vy*tmpBz - vz*tmpBy);
        Ey_ext[i][j][k] = tmpEy + (vz*tmpBx - vx*tmpBz);
        Ez_ext[i][j][k] = tmpEz + (vx*tmpBy - vy*tmpBx);

        Bx_ext[i][j][k] = tmpBx - (vy*tmpEz - vz*tmpEy)/c2;
        By_ext[i][j][k] = tmpBy - (vz*tmpEx - vx*tmpEz)/c2;
        Bz_ext[i][j][k] = tmpBz - (vx*tmpEy - vy*tmpEx)/c2;

        // Local fields ->  v_bulk
        tmpEx = Ex[i][j][k];
        tmpEy = Ey[i][j][k];
        tmpEz = Ez[i][j][k];
        tmpBx = Bxn[i][j][k];
        tmpBy = Byn[i][j][k];
        tmpBz = Bzn[i][j][k];

        Ex[i][j][k] = tmpEx + (vy*tmpBz - vz*tmpBy);
        Ey[i][j][k] = tmpEy + (vz*tmpBx - vx*tmpBz);
        Ez[i][j][k] = tmpEz + (vx*tmpBy - vy*tmpBx);

        Bxn[i][j][k] = tmpBx - (vy*tmpEz - vz*tmpEy)/c2;
        Byn[i][j][k] = tmpBy - (vz*tmpEx - vx*tmpEz)/c2;
        Bzn[i][j][k] = tmpBz - (vx*tmpEy - vy*tmpEx)/c2;

      }
}


/*! Compute the external electric and magnetic field in the lagrangian frame */
void EMfields3D::updateEext(VirtualTopology3D * vct, Grid* grid, Collective *col)
{
  double tmpBx, tmpBy, tmpBz;
  double vx, vy, vz;
  double invrho;


  int ision = 1;

  for (int k=0; k<nzn; k++)
    for (int j=0; j<nyn; j++)
      for (int i=0; i<nxn; i++) {
        // External fields -> v_bulk
        invrho = 1.0/(rhons[ision][i][j][k]+1e-10);
        vx = Jxhs[ision][i][j][k] *grid->getInvVOLn(i,j,k) * invrho;
        vy = Jyhs[ision][i][j][k] *grid->getInvVOLn(i,j,k) * invrho;
        vz = Jzhs[ision][i][j][k] *grid->getInvVOLn(i,j,k) * invrho;
        tmpBx = Bx_ext[i][j][k] + Bxn[i][j][k];
        tmpBy = By_ext[i][j][k] + Byn[i][j][k];
        tmpBz = Bz_ext[i][j][k] + Bzn[i][j][k];
        //cout<< "invrho="<<invrho<<"v="<< vx*vx+vy*vy+vz*vz << "  B="<<tmpBx*tmpBx+tmpBy*tmpBy+tmpBz*tmpBz<<endl;

        Ex_ext[i][j][k] = -(vy*tmpBz - vz*tmpBy);
        Ey_ext[i][j][k] = -(vz*tmpBx - vx*tmpBz);
        Ez_ext[i][j][k] = -(vx*tmpBy - vy*tmpBx);


      }
}

void EMfields3D::setZeroCurrent(VirtualTopology3D * vct)
{
  for (int k=1; k<nzn-1; k++) 
    for (int j=1; j<nyn-1; j++) 
      for (int i=1; i<nxn-1; i++) {
        Jx_ext[i][j][k] = 0;
        Jy_ext[i][j][k] = 0;
        Jz_ext[i][j][k] = 0;
        for (int s=0; s<ns; s++) {
          Jx_ext[i][j][k] -= Jxs[s][i][j][k];
          Jy_ext[i][j][k] -= Jys[s][i][j][k];
          Jz_ext[i][j][k] -= Jzs[s][i][j][k];
        }
      }
  communicateInterp(nxn, nyn, nzn, Jx_ext, 0, 0, 0, 0, 0, 0, vct);
  communicateInterp(nxn, nyn, nzn, Jy_ext, 0, 0, 0, 0, 0, 0, vct);
  communicateInterp(nxn, nyn, nzn, Jz_ext, 0, 0, 0, 0, 0, 0, vct);
  communicateNode_P(nxn, nyn, nzn, Jx_ext, vct);
  communicateNode_P(nxn, nyn, nzn, Jy_ext, vct);
  communicateNode_P(nxn, nyn, nzn, Jz_ext, vct);

  /*
  for (int k=1; k<nzn-1; k++) 
    for (int j=1; j<nyn-1; j++) 
      for (int i=1; i<nxn-1; i++) 
        printf("%g %g %g \n", Jx_ext[i][j][k], Jy_ext[i][j][k], Jz_ext[i][j][k]);

  getchar();
  */
}

void EMfields3D::SetLambda(Grid *grid, Collective* col) {

  if (damping != 0) {
    double dst = 0;
    if (col->getNdim() == 1) 
      dst = col->getDelta()-dx;
    else if (col->getNdim() == 2) 
      dst = col->getDelta()-sqrt(dx*dx + dy*dy);
     else 
      dst = col->getDelta()-sqrt(dx*dx + dy*dy + dz*dz);
    double scale_decay = dst/10.0;
    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++) {
          Lambda[i][j][k]  = 0.0;
          double r;
          if (Cylindrical == 1) r = sqrt(pow(grid->getXN(i,j,k),2.0) + pow(grid->getYN(i,j,k)-Ly/2.0,2.0));
          else r = sqrt(pow(grid->getXN(i,j,k)-Lx/2.0,2.0) + pow(grid->getYN(i,j,k)-Ly/2.0,2.0) + pow(grid->getZN(i,j,k)-Lz/2.0,2.0));
          if (r>dst) {
            Lambda[i][j][k]  = 1.0* tanh((r-dst)/scale_decay);
          }
        }
  }
/*
  for (int i=0; i < nxn; i++) {
    for (int j=0; j < nyn; j++) {
      for (int k=0; k < nzn; k++) {

        double x = grid->getXN(i,j,k);
        double y = grid->getYN(i,j,k);
        double z = grid->getZN(i,j,k);

        double xmin_r = Lx - 75.0 * dx;
        double xmax_r = Lx - 25.0  * dx;

        Lambda[i][j][k] = 0.0;

        if (x > xmin_r) {
          if (x < xmax_r) Lambda[i][j][k] = ((x - xmin_r) /  (xmax_r - xmin_r)) * 4.0 * M_PI / dx;
          else            Lambda[i][j][k] = 4.0 * M_PI / dx;
        }

      }
    }
  }
*/

}
void EMfields3D::SetLambdaSmooth(VirtualTopology3D *vct, Grid *grid, Collective* col) {
//       Adds damping region padded near the edge of the y axis.
    if (damping == 1) {

         double external_radius;
         double scale_decay;
         double r;
         for (int i=0; i < nxn; i++)
           for (int j=0; j < nyn; j++)
             for (int k=0; k < nzn; k++) {
               Lambda[i][j][k]  = 0.0;
               if (!col->getPERIODICY()) {
                   external_radius = col->getL_square();
                   scale_decay = external_radius/2.0;
               r = sqrt( pow(grid->getYN(i,j,k)-Ly/2.0,2.0) );
               if (r>Ly/2-external_radius) {
                 Lambda[i][j][k]  = 1.0; //tanh((r-(Ly/2-external_radius))/scale_decay);
               }
               }
               if (!col->getPERIODICX()) {
                   external_radius = col->getL_square();
                   scale_decay = external_radius/10.0;
               r = grid->getXN(i,j,k);
               if (r<external_radius) {
                 Lambda[i][j][k]  = 1.0;
               }
               }
                 /*  external_radius = Lx/10.;
                   scale_decay = external_radius/3.0;
               r = Lx/2 - fabs(grid->getXN(i,j,k)-Lx/2.0) ;
               if (r<external_radius) {
                   Lambda[i][j][k]  = tanh((r-  external_radius)/scale_decay);
               }*/
             }

         //int Nloop = 1;
         //for (int icount = 0; icount < Nloop; icount++) {
           communicateNodeBC(nxn, nyn, nzn, Lambda, 2, 2, 2, 2, 2, 2, vct);
           applySmoothing(Lambda, nxn, nyn, nzn, vct, col, 0, 0.5);
           grid->interpN2C(LambdaC, Lambda);
           communicateCenterBC(nxc, nyc, nzc, LambdaC, 2, 2, 2, 2, 2, 2, vct);
           //grid->interpC2N(Lambda,LambdaC);
           //communicateNodeBC(nxn, nyn, nzn, Lambda, 2, 2, 2, 2, 2, 2, vct);
         //}
    }
}

void EMfields3D::SetLambda_Harris(Grid *grid, Collective* col) {
//       Adds damping region padded near the edge of the y axis.
    //if (damping == 1 ||col->getCase() == "MHDUCLA") {
         double external_radius;
         double scale_decay;
         double r;

         for (int i=0; i < nxn; i++)
           for (int j=0; j < nyn; j++)
             for (int k=0; k < nzn; k++) {
               Lambda[i][j][k]  = 0.0;
               if (!col->getPERIODICY()) {
                   external_radius = col->getL_square();
                   scale_decay = external_radius/10.0;
               r = sqrt( pow(grid->getYN(i,j,k)-Ly/2.0,2.0) );
               if (r>Ly/2-external_radius) {
                 Lambda[i][j][k]  = pow(tanh((r-(Ly/2-external_radius))/scale_decay),1.0);
               }
               }
               if (!col->getPERIODICX()) {
                   external_radius = col->getL_square();
                   scale_decay = external_radius/10.0;
               //r = sqrt( pow(grid->getXN(i,j,k)-Lx/2.0,2.0) );
               //if (r>Lx/2-external_radius) {
 //                Lambda[i][j][k]  = pow(tanh((r-(Lx/2-external_radius))/scale_decay),1.0);
               r = grid->getXN(i,j,k);
               Lambda[i][j][k] += bspline2( r / dx / 5.0 ,true);
               r= (Lx - grid->getXN(i,j,k));
               Lambda[i][j][k] += bspline2( r / dx / 5.0 ,true);


               }
                 /*  external_radius = Lx/10.;
                   scale_decay = external_radius/3.0;
               r = Lx/2 - fabs(grid->getXN(i,j,k)-Lx/2.0) ;
               if (r<external_radius) {
                   Lambda[i][j][k]  = tanh((r-  external_radius)/scale_decay);
               }*/
             }
   // }
}

void EMfields3D::SetLambdaC_Harris(Grid *grid, Collective* col) {
//       Adds damping region padded near the edge of the y axis.
if (damping == 1) {
  /*
         double external_radius;
         double scale_decay;
         double r;
         for (int i=0; i < nxc; i++)
           for (int j=0; j < nyc; j++)
             for (int k=0; k < nzc; k++) {
               LambdaC[i][j][k]  = 0.0;
               if (!col->getPERIODICY()) {
                   external_radius = col->getL_square();
                   scale_decay = external_radius/2.;
               r = sqrt( pow(grid->getYC(i,j,k)-Ly/2.0,2.0) );
               if (r>Ly/2-external_radius) {
                 LambdaC[i][j][k]  = 1.0* pow(tanh((r-(Ly/2-external_radius))/scale_decay),1.0);
               }
               }
               if (!col->getPERIODICX()) {
                   external_radius = col->getL_square();
                   scale_decay = external_radius/2.;
               r = sqrt( pow(grid->getXC(i,j,k)-Lx/2.0,2.0) );
               if (r>Lx/2-external_radius) {
                 LambdaC[i][j][k]  = 1.0* pow(tanh((r-(Lx/2-external_radius))/scale_decay),1.0);
               }
               }
                 /*  external_radius = Lx/10.;
                   scale_decay = external_radius/3.0;
               r = Lx/2 - fabs(grid->getXN(i,j,k)-Lx/2.0) ;
               if (r<external_radius) {
                   Lambda[i][j][k]  = tanh((r-  external_radius)/scale_decay);
               }*/

  //  } */
         grid->interpN2C(LambdaC, Lambda);
}
}
void EMfields3D::SetLambda_Sphere(Grid *grid, Collective* col) {
//       Adds damping region padded near the edge of the y axis.
    if (damping != 0 ||col->getInnerObject() == "Sphere") {
         double internal_radius;
         double scale_decay;
         double r;
         for (int i=0; i < nxn; i++)
           for (int j=0; j < nyn; j++)
             for (int k=0; k < nzn; k++) {
                   internal_radius = col->getL_square();
                   scale_decay = internal_radius/10.0;
               r = sqrt( pow(grid->getXN(i,j,k)-col->getx_center(),2.0)  +
                       + pow(grid->getYN(i,j,k)-col->gety_center(),2.0)  +
              + pow(grid->getZN(i,j,k)-col->getz_center(),2.0)  );
               if (r<internal_radius) {
                 Lambda[i][j][k]  += tanh((internal_radius - r)/scale_decay);
               }

             }
    }
}
void EMfields3D::SetLambdaC_Sphere(Grid *grid, Collective* col) {
//       Adds damping region padded near the edge of the y axis.
    if (damping != 0 ||col->getInnerObject() == "Sphere") {
         double internal_radius;
         double scale_decay;
         double r;
         for (int i=0; i < nxc; i++)
           for (int j=0; j < nyc; j++)
             for (int k=0; k < nzc; k++) {
                   internal_radius = col->getL_square();
                   scale_decay = internal_radius/10.0;
               r = sqrt( pow(grid->getXC(i,j,k)-col->getx_center(),2.0)  +
                       + pow(grid->getYC(i,j,k)-col->gety_center(),2.0)  +
              + pow(grid->getZC(i,j,k)-col->getz_center(),2.0)  );
               if (r<internal_radius) {
                 Lambda[i][j][k]  += tanh((internal_radius - r)/scale_decay);
               }

             }
    }
}

//Time varying Lambda
void EMfields3D::evolveLambda(VirtualTopology3D *vct, Grid *grid, Collective* col, double piston) {
//       Adds damping region padded near the edge of the y axis.
    if (damping == 1) {
         for (int i=0; i < nxn; i++)
           for (int j=0; j < nyn; j++)
             for (int k=0; k < nzn; k++) {
                Lambda[i][j][k]  = 0.0;

               if (!col->getPERIODICX()) {
               if (grid->getXC(i,j,k) > piston) {
                 Lambda[i][j][k]  = 1.0;
               }
               }

             }

         //int Nloop = 1;
         //for (int icount = 0; icount < Nloop; icount++) {
           communicateNodeBC(nxn, nyn, nzn, Lambda, 2, 2, 2, 2, 2, 2, vct);
           applySmoothing(Lambda, nxn, nyn, nzn, vct, col, 0, 0.5);
           grid->interpN2C(LambdaC, Lambda);
           communicateCenterBC(nxc, nyc, nzc, LambdaC, 2, 2, 2, 2, 2, 2, vct);
           //grid->interpC2N(Lambda,LambdaC);
           //communicateNodeBC(nxn, nyn, nzn, Lambda, 2, 2, 2, 2, 2, 2, vct);
         //}
    }
}


void EMfields3D::setMHDBufferZone(Grid *grid, VirtualTopology3D * vct, Collective* col) {
  //       Adds MHDZone region padded near the edge of the y axis.

    // Setting MHD
    // Set reference values (e.g. for MHD, in buffer zone)
   /* for (int i=0; i<nxn; i++)
      for (int j=0; j<nyn; j++)
        for (int k=0; k<nzn; k++) {
          Exth[i][j][k] +=  (Ex_rs[i][j][k] -  Exth[i][j][k])*Lambda[i][j][k];
          Eyth[i][j][k] +=  (Ey_rs[i][j][k] -  Eyth[i][j][k])*Lambda[i][j][k];
          Ezth[i][j][k] +=  (Ez_rs[i][j][k] -  Ezth[i][j][k])*Lambda[i][j][k];
          Ex[i][j][k] +=  (Ex_rs[i][j][k] -  Ex[i][j][k])*Lambda[i][j][k];
          Ey[i][j][k] +=  (Ey_rs[i][j][k] -  Ey[i][j][k])*Lambda[i][j][k];
          Ez[i][j][k] +=  (Ez_rs[i][j][k] -  Ez[i][j][k])*Lambda[i][j][k];

        } */
  //if (damping == 1 ) {
    double gate=1e-5;

    //if (col->getLambdaField() == "yes") {
/*
    weight_threshold(Ex,Lambda,Ex_rs,gate,nxn,nyn,nzn);
      weight_threshold(Ey,Lambda,Ey_rs,gate,nxn,nyn,nzn);
      weight_threshold(Ez,Lambda,Ez_rs,gate,nxn,nyn,nzn);
      weight_threshold(Exth,Lambda,Ex_rs,gate,nxn,nyn,nzn);
      weight_threshold(Eyth,Lambda,Ey_rs,gate,nxn,nyn,nzn);
      weight_threshold(Ezth,Lambda,Ez_rs,gate,nxn,nyn,nzn);
*/
        weight_avg(Ex,Lambda,Ex_rs,nxn,nyn,nzn);
      weight_avg(Ey,Lambda,Ey_rs,nxn,nyn,nzn);
      weight_avg(Ez,Lambda,Ez_rs,nxn,nyn,nzn);

      weight_avg(Exth,Lambda,Ex_rs,nxn,nyn,nzn);
      weight_avg(Eyth,Lambda,Ey_rs,nxn,nyn,nzn);
      weight_avg(Ezth,Lambda,Ez_rs,nxn,nyn,nzn);

    //}
  //}
    //applySmoothing(Ex,Ey,Ez, nxn, nyn, nzn, vct, col);

/*
    weight_threshold(Bxn,Lambda,Bx_rs,gate,nxn,nyn,nzn);
    weight_threshold(Byn,Lambda,By_rs,gate,nxn,nyn,nzn);
    weight_threshold(Bzn,Lambda,Bz_rs,gate,nxn,nyn,nzn);

    weight_threshold(Bxc,LambdaC,Bxc_rs,gate,nxc,nyc,nzc);
    weight_threshold(Byc,LambdaC,Byc_rs,gate,nxc,nyc,nzc);
    weight_threshold(Bzc,LambdaC,Bzc_rs,gate,nxc,nyc,nzc);
*/
    weight_avg(Bxn,Lambda,Bx_rs,nxn,nyn,nzn);
    weight_avg(Byn,Lambda,By_rs,nxn,nyn,nzn);
    weight_avg(Bzn,Lambda,Bz_rs,nxn,nyn,nzn);

    weight_avg(Bxc,LambdaC,Bxc_rs,nxc,nyc,nzc);
    weight_avg(Byc,LambdaC,Byc_rs,nxc,nyc,nzc);
    weight_avg(Bzc,LambdaC,Bzc_rs,nxc,nyc,nzc);

      // communicate ghost
  communicateCenterBC(nxc, nyc, nzc, Bxc, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Byc, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Bzc, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);



}
void EMfields3D::SetLambdaCylinderY(Grid *grid, Collective* col) {

  double xc=x_center;
  double yc=y_center;
  double zc=z_center;
  if (damping != 0) {
    double dst = col->getDelta();
    double scale_decay = dst/10.0;
    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++) {
          Lambda[i][j][k]  = 0.0;
          double r = sqrt(pow(grid->getXN(i,j,k)-xc,2.0) + pow(grid->getZN(i,j,k)-zc,2.0));
          if (r>dst) {
            Lambda[i][j][k]  = 1.0* tanh((r-dst)/scale_decay);
          }
        }

    for (int i=0; i < nxc; i++)
      for (int j=0; j < nyc; j++)
        for (int k=0; k < nzc; k++) {
          LambdaC[i][j][k]  = 0.0;
          double r = sqrt(pow(grid->getXC(i,j,k)-xc,2.0) + pow(grid->getZC(i,j,k)-zc,2.0));
          if (r>dst) {
            LambdaC[i][j][k]  = 1.0* tanh((r-dst)/scale_decay);
          }
        }
  }

}

double*** EMfields3D::getLambda() {
  return(Lambda);
}
double*** EMfields3D::getLambdaC() {
  return(LambdaC);
}
/*! get Lambda  Cell based(X,Y,Z) */
double& EMfields3D::getLambda(int indexX, int indexY, int indexZ) const {
  return (LambdaC[indexX][indexY][indexZ]);
}
/*! get Lambda  Cell based(X,Y,Z) */
double EMfields3D::getLambda(Grid *grid, double x, double y, double z) {

      double Lamp;
      const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz, inv_vol = 1.0 / dx / dy /dz;

        //const double ixd = floor((x - dx/2.0 - xStart) * inv_dx);
      //const double iyd = floor((y - dy/2.0 - yStart) * inv_dy);
      //const double izd = floor((z - dz/2.0 - zStart) * inv_dz);
      const double ixd = floor((x - xStart) * inv_dx);
      const double iyd = floor((y - yStart) * inv_dy);
      const double izd = floor((z - zStart) * inv_dz);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x;
      eta [1] = grid->getYN(ix,iy,iz) - y;
      zeta[1] = grid->getZN(ix,iy,iz) - z;


          const double weight000 = xi[0] * eta[0] * zeta[0] * inv_vol;
          const double weight001 = xi[0] * eta[0] * zeta[1] * inv_vol;
          const double weight010 = xi[0] * eta[1] * zeta[0] * inv_vol;
          const double weight011 = xi[0] * eta[1] * zeta[1] * inv_vol;
          const double weight100 = xi[1] * eta[0] * zeta[0] * inv_vol;
          const double weight101 = xi[1] * eta[0] * zeta[1] * inv_vol;
          const double weight110 = xi[1] * eta[1] * zeta[0] * inv_vol;
          const double weight111 = xi[1] * eta[1] * zeta[1] * inv_vol;

            //cout << inv_vol<< "  " << 1.0/ dx / dy / dz <<"  x=" << x - grid->getXN(ix-1,iy  ,iz  ) <<"  y="<<y - grid->getYN(ix  ,iy-1,iz  )<< "  z="<< z - grid->getZN(ix  ,iy  ,iz-1)<<" weight" << weight000 +weight001 +weight010 +weight011 +weight100 + weight101 +weight110 + weight111 << endl;
            //cout << weight000 + weight001 + weight010 + weight011 + weight100 + weight101  + weight110 + weight111 <<endl;
          Lamp = weight000 * (Lambda[ix][iy][iz]             );
          Lamp += weight001 * (Lambda[ix][iy][iz - 1]         );
          Lamp += weight010 * (Lambda[ix][iy - 1][iz]         );
          Lamp += weight011 * (Lambda[ix][iy - 1][iz - 1]     );
          Lamp += weight100 * (Lambda[ix - 1][iy][iz]         );
          Lamp += weight101 * (Lambda[ix - 1][iy][iz - 1]     );
          Lamp += weight110 * (Lambda[ix - 1][iy - 1][iz]     );
          Lamp += weight111 * (Lambda[ix - 1][iy - 1][iz - 1] );

   return(Lamp);
}

void EMfields3D::setRhoInitIons(Grid* grid, Collective* col) {
  eq(rhon_ion, rhons[1], nxc, nyc, nzc);
}

void EMfields3D::setRhoInit(Grid* grid, Collective* col) {

  for (int is=0; is<ns; is++) 
    for (int i=0; i<nxc; i++)
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          rhocs[is][i][j][k] = col->getRHOinit(is);
        }

}
void EMfields3D::setRhoInitFromN(Grid* grid, Collective* col) {

    for (int is = 0; is < ns; is++) {
      grid->interpN2C(rhocs, is, rhons);
      //grid->interpN2C(rhocs0, is, rhons);
    }
}
//Set refernece state from existing state.
// Basically the idea is to copy in memory a spcific state needed later.
void EMfields3D::setReferenceState(Grid* grid,Collective* col,  VirtualTopology3D * vct) {

  eq(Ex_rs, Ex, nxn, nyn, nzn);
  eq(Ey_rs, Ey, nxn, nyn, nzn);
  eq(Ez_rs, Ez, nxn, nyn, nzn);
  communicateNodeBC(nxn, nyn, nzn, Ex_rs,   col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ey_rs,   col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ez_rs,   col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);


  eq(Bx_rs, Bxn, nxn, nyn, nzn);
  eq(By_rs, Byn, nxn, nyn, nzn);
  eq(Bz_rs, Bzn, nxn, nyn, nzn);
  communicateNodeBC(nxn, nyn, nzn, Bx_rs, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_rs, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_rs, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


  eq(Bxc_rs, Bxc, nxc, nyc, nzc);
  eq(Byc_rs, Byc, nxc, nyc, nzc);
  eq(Bzc_rs, Bzc, nxc, nyc, nzc);
  communicateCenterBC(nxc, nyc, nzc, Bxc_rs, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Byc_rs, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Bzc_rs, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);




  eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
    for (int is = 0; is < ns; is++) {
      communicateNodeBC(nxn, nyn, nzn, rhons_rs[is], 2, 2, 2, 2, 2, 2, vct);

      grid->interpN2C(rhocs_rs, is, rhons_rs);
      communicateCenterBC(nxc, nyc, nzc, rhocs_rs[is], 2, 2, 2, 2, 2, 2, vct);
    }
  eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
  eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
  eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
   communicateNodeBC(nxn, nyn, nzn, Jxs_rs[is], 2, 2, 2, 2, 2, 2, vct);
   communicateNodeBC(nxn, nyn, nzn, Jys_rs[is], 2, 2, 2, 2, 2, 2, vct);
   communicateNodeBC(nxn, nyn, nzn, Jzs_rs[is], 2, 2, 2, 2, 2, 2, vct);
  }
  eq(pXXsn_rs, pXXsn, nxn, nyn, nzn, ns);
  eq(pYYsn_rs, pYYsn, nxn, nyn, nzn, ns);
  eq(pZZsn_rs, pZZsn, nxn, nyn, nzn, ns);
  for (int is = 0; is < ns; is++) {
     communicateNodeBC(nxn, nyn, nzn, pXXsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
     communicateNodeBC(nxn, nyn, nzn, pYYsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
     communicateNodeBC(nxn, nyn, nzn, pZZsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
    }
}
//Set reference state from existing state.
// This is no longer used as now it reads the new state from a file
void EMfields3D::updateReferenceState(Grid* grid,Collective* col,  VirtualTopology3D * vct, double time) {

  int ncr = 3;
  double time_form;
  // left boudnary for now. To be improved


  eqValue(0.0, MaskC, nxc, nyc, nzc);
  eqValue(0.0, Mask, nxn, nyn, nzn);
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
  for (int i=1; i<=ncr ;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++) {
        MaskC[i][j][k] = 1.0;
      }

  for (int i=1; i<=ncr ;i++)
    for (int j=1; j< grid->getNYN()-1;j++)
      for (int k=1; k< grid->getNZN()-1;k++) {
        Mask[i][j][k] = 1.0;
      }
  }
  // Gianni: I don't like this mask being repeated every time. Wasteful
  // We'll fix it later

  time_form = time / TimeScale;
  if (time_form > 1.0)
    time_form = 1.0;

  double exnew = E0x * time_form;
  double eynew = E0y * time_form;
  double eznew = E0z * time_form;
  addscale(exnew, Ex_rs, Mask, nxn, nyn, nzn);
  addscale(eynew, Ey_rs, Mask, nxn, nyn, nzn);
  addscale(eznew, Ez_rs, Mask, nxn, nyn, nzn);
  communicateNodeBC(nxn, nyn, nzn, Ex_rs,   col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ey_rs,   col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ez_rs,   col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  double bxnew = B0x * time_form;
  double bynew = B0y * time_form;
  double bznew = B0z * time_form;
  addscale(bxnew, Bx_rs, Mask, nxn, nyn, nzn);
  addscale(bynew, By_rs, Mask, nxn, nyn, nzn);
  addscale(bznew, Bz_rs, Mask, nxn, nyn, nzn);
  communicateNodeBC(nxn, nyn, nzn, Bx_rs, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_rs, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_rs, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


  addscale(bxnew, Bxc_rs, MaskC, nxc, nyc, nzc);
  addscale(bynew, Byc_rs, MaskC, nxc, nyc, nzc);
  addscale(bznew, Bzc_rs, MaskC, nxc, nyc, nzc);
  communicateCenterBC(nxc, nyc, nzc, Bxc_rs, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Byc_rs, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Bzc_rs, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


  for (int is = 0; is < ns; is++) {
    double rhonew = time_form * qom[is] / fabs(qom[is]) * rhoINIT[is] / FourPI;
    addscale(rhonew, rhons[is], MaskC, nxc, nyc, nzc);

    communicateNodeBC(nxn, nyn, nzn, rhons_rs[is], 2, 2, 2, 2, 2, 2, vct);

    grid->interpN2C(rhocs_rs, is, rhons_rs);
    communicateCenterBC(nxc, nyc, nzc, rhocs_rs[is], 2, 2, 2, 2, 2, 2, vct);
    double jxnew = rhonew * u0[is];
    double jynew = rhonew * v0[is];
    double jznew = rhonew * w0[is];

    addscale(jxnew, Jxs_rs[is], Mask, nxn, nyn, nzn);
    addscale(jynew, Jys_rs[is], Mask, nxn, nyn, nzn);
    addscale(jznew, Jzs_rs[is], Mask, nxn, nyn, nzn);
    communicateNodeBC(nxn, nyn, nzn, Jxs_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, Jys_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, Jzs_rs[is], 2, 2, 2, 2, 2, 2, vct);
    double pxxnew = rhonew * (pow(u0[is],2.0)+pow(uth[is],2.0) ) ;
    double pyynew = rhonew * (pow(v0[is],2.0)+pow(vth[is],2.0) ) ;
    double pzznew = rhonew * (pow(w0[is],2.0)+pow(wth[is],2.0) ) ;

    addscale(pxxnew, pXXsn_rs[is], Mask, nxn, nyn, nzn);
    addscale(pyynew, pYYsn_rs[is], Mask, nxn, nyn, nzn);
    addscale(pzznew, pZZsn_rs[is], Mask, nxn, nyn, nzn);
    communicateNodeBC(nxn, nyn, nzn, pXXsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, pYYsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, pZZsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
  }

}


//Set refernece state from existing state.
// Basically the idea is to copy in memory a spcific state needed later.
void EMfields3D::updateReferenceStateFromFile(Grid* grid,Collective* col,  VirtualTopology3D * vct, double time) {

  if (vct->getCartesian_rank() == 0)
      cout << "*** Read Boundary from Time Series  At TIME = "<< time <<"   ***" << endl;


  int ncr = 3;
  double time_form;
  // left boudnary for now. To be improved

  // Expected order:
  //time Bx By Bz Ex Ey Ez Vex Vey Vez Vix Viy Viz Rho VThe Vthi

  times_at_time = col->getTimes(time);
    //cout << "time=  " << time<< "  interp time="<< times_at_time[0]<< endl;

  if (vct->getCartesian_rank() == 0)
        cout << "By = "<< times_at_time[2]  << endl;


  eqValue(0.0, MaskC, nxc, nyc, nzc);
  eqValue(0.0, Mask, nxn, nyn, nzn);
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
  for (int i=0; i<=ncr ;i++)
    for (int j=0; j< grid->getNYC()-1;j++)
      for (int k=0; k< grid->getNZC()-1;k++) {
        MaskC[i][j][k] = 1.0;
      }

  for (int i=0; i<=ncr ;i++)
    for (int j=0; j< grid->getNYN()-1;j++)
      for (int k=0; k< grid->getNZN()-1;k++) {
        Mask[i][j][k] = 1.0;
      }
  }
  // Gianni: I don't like this mask being repeated every time. Wasteful
  // We'll fix it later

  double ebc[3];

    // Assuming E = - ve x B
    cross_product(times_at_time[4],times_at_time[5],times_at_time[6],times_at_time[1],times_at_time[2],times_at_time[3],ebc);
    scale(ebc,-1.0,3);


  eqValue_mask(ebc[0], Ex_rs, Mask, nxn, nyn, nzn);
  eqValue_mask(ebc[1], Ey_rs, Mask, nxn, nyn, nzn);
  eqValue_mask(ebc[2], Ez_rs, Mask, nxn, nyn, nzn);
  communicateNodeBC(nxn, nyn, nzn, Ex_rs,   col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ey_rs,   col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Ez_rs,   col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  eqValue_mask(times_at_time[1], Bx_rs, Mask, nxn, nyn, nzn);
  eqValue_mask(times_at_time[2], By_rs, Mask, nxn, nyn, nzn);
  eqValue_mask(times_at_time[3], Bz_rs, Mask, nxn, nyn, nzn);
  communicateNodeBC(nxn, nyn, nzn, Bx_rs, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_rs, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_rs, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


  eqValue_mask(times_at_time[1], Bxc_rs, MaskC, nxc, nyc, nzc);
  eqValue_mask(times_at_time[2], Byc_rs, MaskC, nxc, nyc, nzc);
  eqValue_mask(times_at_time[3], Bzc_rs, MaskC, nxc, nyc, nzc);
  communicateCenterBC(nxc, nyc, nzc, Bxc_rs, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Byc_rs, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateCenterBC(nxc, nyc, nzc, Bzc_rs, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


  for (int is = 0; is < ns; is++) {
    double rhonew = times_at_time[7] * qom[is] / fabs(qom[is]) / FourPI;
    eqValue_mask(rhonew, rhons_rs[is], Mask, nxn, nyn, nzn);

    communicateNodeBC(nxn, nyn, nzn, rhons_rs[is], 2, 2, 2, 2, 2, 2, vct);

    grid->interpN2C(rhocs_rs, is, rhons_rs);
    communicateCenterBC(nxc, nyc, nzc, rhocs_rs[is], 2, 2, 2, 2, 2, 2, vct);

    double jxnew = rhonew * times_at_time[4];
    double jynew = rhonew * times_at_time[5];
    double jznew = rhonew * times_at_time[6];



    eqValue_mask(jxnew, Jxs_rs[is], Mask, nxn, nyn, nzn);
    eqValue_mask(jynew, Jys_rs[is], Mask, nxn, nyn, nzn);
    eqValue_mask(jznew, Jzs_rs[is], Mask, nxn, nyn, nzn);
    communicateNodeBC(nxn, nyn, nzn, Jxs_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, Jys_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, Jzs_rs[is], 2, 2, 2, 2, 2, 2, vct);
    double pxxnew = rhonew * (pow(times_at_time[4],2.0)+pow(times_at_time[8 + is],2.0) ) ;
    double pyynew = rhonew * (pow(times_at_time[5],2.0)+pow(times_at_time[8 + is],2.0) ) ;
    double pzznew = rhonew * (pow(times_at_time[6],2.0)+pow(times_at_time[8 + is],2.0) ) ;

    eqValue_mask(pxxnew, pXXsn_rs[is], Mask, nxn, nyn, nzn);
    eqValue_mask(pyynew, pYYsn_rs[is], Mask, nxn, nyn, nzn);
    eqValue_mask(pzznew, pZZsn_rs[is], Mask, nxn, nyn, nzn);
    communicateNodeBC(nxn, nyn, nzn, pXXsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, pYYsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
    communicateNodeBC(nxn, nyn, nzn, pZZsn_rs[is], 2, 2, 2, 2, 2, 2, vct);
  }

}
// Compute the charge density from the 
void EMfields3D::chargeFromCurrent(Grid* grid, VirtualTopology3D * vct) {
  // Total current
  eqValue(0.0, tempX, nxn, nyn, nzn);
  eqValue(0.0, tempY, nxn, nyn, nzn);
  eqValue(0.0, tempZ, nxn, nyn, nzn);
  for (int is=0; is<ns; is++) {
    for (int i=1; i<nxn-1; i++)
      for (int j=1; j<nyn-1; j++) 
        for (int k=1; k<nzn-1; k++) {
          tempX[i][j][k] += Jxhs[is][i][j][k]*grid->getInvVOLn(i,j,k);
          tempY[i][j][k] += Jyhs[is][i][j][k]*grid->getInvVOLn(i,j,k);
          tempZ[i][j][k] += Jzhs[is][i][j][k]*grid->getInvVOLn(i,j,k);
        }
  }
  for (int i=1; i<nxn-1; i++)
    for (int j=1; j<nyn-1; j++) 
      for (int k=1; k<nzn-1; k++) {
        double mex, mey, mez;
        productMassE(&mex, &mey, &mez, Exth, Eyth, Ezth, i, j, k);
        tempX[i][j][k] += mex*grid->getInvVOLn(i,j,k);
        tempY[i][j][k] += mey*grid->getInvVOLn(i,j,k);
        tempZ[i][j][k] += mez*grid->getInvVOLn(i,j,k);
      }

  if (Cylindrical == 1) grid->divN2C_cyl(tempC, tempX, tempY, tempZ);
  else grid->divN2C(tempC, tempX, tempY, tempZ);


  // drho_i/dt
  // Old rho_i on the centers
  grid->interpN2C(tempXC, rhon_ion);

  // New rho for the ions
  double ma = 1.0;
  scale(rhon_ion, (1-ma), nxn, nyn, nzn);
  addscale(ma, rhon_ion, rhons[1], nxc, nyc, nzc);

  // New rho_i on the centers
  grid->interpN2C(tempZC, rhon_ion);
  
  // d rho_i / dt

  for (int i=1; i<nxc-1; i++)
    for (int j=1; j<nyc-1; j++) 
      for (int k=1; k<nzc-1; k++) {
        double diff_rhoi = tempZC[i][j][k]-tempXC[i][j][k];
        double rhoe_new = rhocs[0][i][j][k] - diff_rhoi; 
        rhocs[0][i][j][k] = rhoe_new - dt*tempC[i][j][k];
      }
  communicateCenterBC(nxc, nyc, nzc, rhocs[0], 2, 2, 2, 2, 2, 2, vct);
  grid->interpC2N(rhons[0], rhocs[0]);
  communicateNode_P(nxn, nyn, nzn, rhons, 0, vct);
  communicateCenterBC(nxc, nyc, nzc, tempZC, 2, 2, 2, 2, 2, 2, vct);
  grid->interpC2N(rhons[1], tempZC);
  communicateNode_P(nxn, nyn, nzn, rhons, 1, vct);
}

void EMfields3D::copyCharge() {
  eq(rhon_old, rhon, nxn, nyn, nzn);
}
 
void EMfields3D::computeRhoINJ() {
  eq(rhon_inj, rhon, nxn, nyn, nzn);
  #ifndef __ELECTROSTATIC__
  sub(rhon_inj, rhon_old, nxn, nyn, nzn);
  #endif
  
  // Test
  //for (int i = 0; i < nxn; i++)
  //  for (int j = 0; j < nyn; j++)
  //    for (int k = 0; k < nzn; k++) {
  //      double x = (i-1)*dx;
  //      rhon_inj[i][j][k] = cos(x*2*M_PI/Lx);
  //    }
  double norm =  norm2P(rhon_inj,nxn, nyn, nzn);
  if (norm == 0) PCnonzero = false;
  else           PCnonzero = true;
}
 
// Compute the divergence of E
void EMfields3D::divergenceOfE(Grid* grid, VirtualTopology3D * vct, double ma) {
  //if (Cylindrical == 1) grid->divN2C_cyl(divE, Ex, Ey, Ez);
  //else grid->divN2C(divE, Ex, Ey, Ez);

  //communicateCenterBC(nxc, nyc, nzc, divE, 2, 2, 2, 2, 2, 2, vct);
  //grid->interpC2N(divE, tempC);


  scale(resdiv, divE_average, -1.0/FourPI, ns, nxc, nyc, nzc);
 // grid->interpN2C(rhoc, rhon_average);
 // communicateCenterBC(nxc, nyc, nzc, rhoc, 2, 2, 2, 2, 2, 2, vct);

  addscale(1.0, resdiv, rhoc_avg, ns, nxc, nyc, nzc);

  // Obtain electron charge density
/*  grid->interpN2C(tempC, rhons[0]);
  communicateCenterBC(nxc, nyc, nzc, tempC, 2, 2, 2, 2, 2, 2, vct);
  if (ns > 2) {
  grid->interpN2C(tempXC, rhons[2]);
  communicateCenterBC(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
  addscale(1.0, tempC, tempXC, nxc, nyc, nzc);
}*/

  for ( int is = 0; is < ns; is++)
    for ( int i = 0; i < nxc; i++)
      for ( int j = 0; j < nyc; j++)
        for ( int k = 0; k < nzc; k++) {
        resdiv[is][i][j][k] = resdiv[is][i][j][k]  / (rhoc_avg_sp[is][i][j][k]-1e-10) * ma;// / ma;
      }
  for ( int is = 0; is < ns; is++)
  communicateCenterBC(nxc, nyc, nzc, resdiv[is], 2, 2, 2, 2, 2, 2, vct);


}

/*! Gauss's law correction, Chen & Toth (2019) Sec. 2.3.2.
 *  Solves  lap(phi) = div(E^{n+1}) - 4 pi rho~_c^{n+1}   (eq. 36)
 *  with    rho~_c^{n+1} = gamma rho~_c^{n+3/2} + (1-gamma) rho_c^{n+1/2}   (eq. 38).
 *  On entry: rhons/rhon hold the charge density of the particles after the push (rho~^{n+3/2}),
 *  rhoc still holds rho_c^{n+1/2} from GatherMoments, Ex/Ey/Ez hold E^{n+1}.
 *  On exit:  phiGauss (centers, ghosts filled) and rhoeGauss (sum of the electron species, nodes). */
void EMfields3D::gaussGlobalPhi(Grid* grid, VirtualTopology3D * vct, Collective *col, const bool *isElectron) {
  // electron charge density on the nodes, denominator of eq. (44)
  eqValue(0.0, rhoeGauss, nxn, nyn, nzn);
  for (int is = 0; is < ns; is++)
    if (isElectron[is])
      for (int i = 0; i < nxn; i++)
        for (int j = 0; j < nyn; j++)
          for (int k = 0; k < nzn; k++)
            rhoeGauss[i][j][k] += rhons[is][i][j][k];

  // source of eq. (36)
  double mean, rms, maxabs;
  gaussResidual(grid, col, mean, rms, maxabs);

  // fully periodic box: the Laplacian is singular, the source must have zero mean
  const bool periodic = col->getPERIODICX() && col->getPERIODICY() && col->getPERIODICZ();
  if (periodic)
    for (int i = 1; i < nxc - 1; i++)
      for (int j = 1; j < nyc - 1; j++)
        for (int k = 1; k < nzc - 1; k++)
          gaussRhs[i][j][k] -= mean;

  if (vct->getCartesian_rank() == 0)
    printf("*** GAUSS CORRECTION *** before: rms(div E - 4 pi rho) = %e, max = %e, mean = %e\n", rms, maxabs, mean);

  // solve lap(phi) = source with the same Laplacian as the Poisson correction
  const int dim = (nxc - 2) * (nyc - 2) * (nzc - 2);
  double *xkrylov = new double[dim];
  double *bkrylov = new double[dim];
  eqValue(0.0, xkrylov, dim);
  phys2solver(bkrylov, gaussRhs, nxc, nyc, nzc);
  GMRES(&Field::PoissonImage, xkrylov, dim, bkrylov, 20, col->getNiterGMRES(), col->getPOISStol(), grid, vct, col, this);
  solver2phys(phiGauss, xkrylov, nxc, nyc, nzc);
  communicateCenterBC(nxc, nyc, nzc, phiGauss, 2, 2, 2, 2, 2, 2, vct);
  delete[]xkrylov;
  delete[]bkrylov;
}

/*! Gauss's law residual on the centers, written into gaussRhs:
 *  R = div(E^{n+1}) - 4 pi [ gamma rho~_c^{n+3/2} + (1-gamma) rho_c^{n+1/2} ]   (eqs. 36, 38)
 *  Expects rhon = rho of the current particle positions, rhoc = rho_c^{n+1/2}, Ex/Ey/Ez = E^{n+1}. */
void EMfields3D::gaussResidual(Grid* grid, Collective *col, double &mean, double &rms, double &maxabs) {
  const double gam = col->getGaussGamma();
  grid->interpN2C(gaussRhs, rhon);
  grid->divN2C(tempC, Ex, Ey, Ez);
  double sum = 0.0, sum2 = 0.0, mx = 0.0;
  for (int i = 1; i < nxc - 1; i++)
    for (int j = 1; j < nyc - 1; j++)
      for (int k = 1; k < nzc - 1; k++) {
        const double rho_np1 = gam * gaussRhs[i][j][k] + (1.0 - gam) * rhoc[i][j][k];
        gaussRhs[i][j][k] = tempC[i][j][k] - FourPI * rho_np1;
        sum  += gaussRhs[i][j][k];
        sum2 += gaussRhs[i][j][k] * gaussRhs[i][j][k];
        mx = max(mx, fabs(gaussRhs[i][j][k]));
      }
  double loc[3] = {sum, sum2, double((nxc - 2) * (nyc - 2) * (nzc - 2))};
  double glob[3];
  MPI_Allreduce(loc, glob, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&mx, &maxabs, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  mean = glob[0] / glob[2];
  rms  = sqrt(glob[1] / glob[2]);
}

/*! Diagnostic: append cycle, rms, max, mean of the Gauss's law residual to GaussResidual.txt;
 *  if writeMap, each process also writes x, y, z, R on its centers to GaussResidualMap_<rank>_<cycle>.txt */
void EMfields3D::writeGaussResidual(Grid* grid, VirtualTopology3D * vct, Collective *col, int cycle, bool writeMap) {
  double mean, rms, maxabs;
  gaussResidual(grid, col, mean, rms, maxabs);
  const string dir = col->getSaveDirName();
  if (vct->getCartesian_rank() == 0) {
    FILE *fd = fopen((dir + "/GaussResidual.txt").c_str(), "a");
    fprintf(fd, "%d %.8e %.8e %.8e\n", cycle, rms, maxabs, mean);
    fclose(fd);
  }
  if (writeMap) {
    char name[256];
    sprintf(name, "%s/GaussResidualMap_%03d_%06d.txt", dir.c_str(), vct->getCartesian_rank(), cycle);
    FILE *fd = fopen(name, "w");
    for (int i = 1; i < nxc - 1; i++)
      for (int j = 1; j < nyc - 1; j++)
        for (int k = 1; k < nzc - 1; k++)
          fprintf(fd, "%.6e %.6e %.6e %.8e\n", grid->getXC(i, j, k), grid->getYC(i, j, k), grid->getZC(i, j, k), gaussRhs[i][j][k]);
    fclose(fd);
  }
}

// Compute the divergence of B
void EMfields3D::divergenceOfB(Grid* grid, VirtualTopology3D * vct) {
  if (Cylindrical == 1) grid->divC2N_cyl(divB, Bxc, Byc, Bzc);
  else grid->divC2N(divB, Bxc, Byc, Bzc);

  /*
  if (Cylindrical == 1) {
    grid->curlN2C_cyl(tempXC, tempYC, tempZC, Ex, Ey, Ez);
  } else {
    grid->curlN2C(tempXC, tempYC, tempZC, Ex, Ey, Ez);
  }
  communicateCenterBC(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
  communicateCenterBC(nxc, nyc, nzc, tempYC, 2, 2, 2, 2, 2, 2, vct);
  communicateCenterBC(nxc, nyc, nzc, tempZC, 2, 2, 2, 2, 2, 2, vct);
  if (Cylindrical == 1) grid->divC2N_cyl(divB, tempXC, tempYC, tempZC);
  else grid->divC2N(divB, tempXC, tempYC, tempZC);
*/
}


/*! fix the B boundary when running gem */
void EMfields3D::fixBgem(Grid * grid, VirtualTopology3D * vct) {
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    for (int i = 0; i < nxc; i++)
      for (int k = 0; k < nzc; k++) {
        Bxc[i][nyc - 1][k] = B0x * tanh((grid->getYC(i, nyc - 1, k) - Ly / 2) / delta);
        Bxc[i][nyc - 2][k] = Bxc[i][nyc - 1][k];
        Bxc[i][nyc - 3][k] = Bxc[i][nyc - 1][k];
        Byc[i][nyc - 1][k] = B0y;
        Bzc[i][nyc - 1][k] = B0z;
        Bzc[i][nyc - 2][k] = B0z;
        Bzc[i][nyc - 3][k] = B0z;
      }
  }
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    for (int i = 0; i < nxc; i++)
      for (int k = 0; k < nzc; k++) {
        Bxc[i][0][k] = B0x * tanh((grid->getYC(i, 0, k) - Ly / 2) / delta);
        Bxc[i][1][k] = Bxc[i][0][k];
        Bxc[i][2][k] = Bxc[i][0][k];
        Byc[i][0][k] = B0y;
        Bzc[i][0][k] = B0z;
        Bzc[i][1][k] = B0z;
        Bzc[i][2][k] = B0z;
      }
  }
  if (vct->getXright_neighbor()==MPI_PROC_NULL) {
      for (int j=0; j < nyc;j++)
      for (int k=0; k < nzc;k++) {
      Bxc[nxc-1][j][k] = B0x*tanh((grid->getYC(nxc-1,j,k) - Ly/2)/delta);
      Bxc[nxc-2][j][k] = Bxc[nxc-1][j][k];
      Bxc[nxc-3][j][k] = Bxc[nxc-1][j][k];
      Byc[nxc-1][j][k] = B0y;
      Bzc[nxc-1][j][k] = B0z;
      Bzc[nxc-2][j][k] = B0z;
      Bzc[nxc-3][j][k] = B0z;

    }

  }
  if (vct->getXleft_neighbor()==MPI_PROC_NULL) {
      for (int j=0; j < nyc;j++)
      for (int k=0; k < nzc;k++) {
      Bxc[0][j][k] = B0x*tanh((grid->getYC(0,j,k) - Ly/2)/delta);
      Bxc[1][j][k] = Bxc[0][j][k];
      Bxc[2][j][k] = Bxc[0][j][k];
      Byc[0][j][k] = B0y;
      Bzc[0][j][k] = B0z;
      Bzc[1][j][k] = B0z;
      Bzc[2][j][k] = B0z;
    }
  }
}


/*! fix the B boundary when running gem */
void EMfields3D::fixBdiscontinuity(Grid * grid, VirtualTopology3D * vct) {
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    for (int i = 0; i < nxc; i++)
      for (int k = 0; k < nzc; k++) {
        Bxc[i][nyc - 1][k] = B1x;
        Bxc[i][nyc - 2][k] = Bxc[i][nyc - 1][k];
        Bxc[i][nyc - 3][k] = Bxc[i][nyc - 1][k];
        Byc[i][nyc - 1][k] = B1y;
        Bzc[i][nyc - 1][k] = B1z;
        Bzc[i][nyc - 2][k] = B1z;
        Bzc[i][nyc - 3][k] = B1z;
      }
  }
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    for (int i = 0; i < nxc; i++)
      for (int k = 0; k < nzc; k++) {
        Bxc[i][0][k] = B0x;
        Bxc[i][1][k] = Bxc[i][0][k];
        Bxc[i][2][k] = Bxc[i][0][k];
        Byc[i][0][k] = B0y;
        Bzc[i][0][k] = B0z;
        Bzc[i][1][k] = B0z;
        Bzc[i][2][k] = B0z;
      }
  }
  if (vct->getXright_neighbor()==MPI_PROC_NULL) {
      for (int j=0; j < nyc;j++)
      for (int k=0; k < nzc;k++) {
        if (grid->getYC(nxc-1, j, k) - Ly / 2 > 0.0) {
          Bxc[nxc-1][j][k] = B1x;
        Byc[nxc-1][j][k] = B1y;
            Bzc[nxc-1][j][k] = B1z;}
          else{
              Bxc[nxc-1][j][k] = B0x;
              Byc[nxc-1][j][k] = B0y;
              Bzc[nxc-1][j][k] = B0z;}

      Bxc[nxc-2][j][k] = Bxc[nxc-1][j][k];
      Bxc[nxc-3][j][k] = Bxc[nxc-1][j][k];
      Bzc[nxc-2][j][k] = Bzc[nxc-1][j][k];
      Bzc[nxc-3][j][k] = Bzc[nxc-1][j][k];

    }

  }
  if (vct->getXleft_neighbor()==MPI_PROC_NULL) {
      for (int j=0; j < nyc;j++)
      for (int k=0; k < nzc;k++) {

        if (grid->getYC(0, j, k) - Ly / 2 > 0.0) {
                  Bxc[0][j][k] = B1x;
                Byc[0][j][k] = B1y;
                    Bzc[0][j][k] = B1z;}
        else{
                      Bxc[0][j][k] = B0x;
                      Byc[0][j][k] = B0y;
                      Bzc[0][j][k] = B0z;}

      Bxc[1][j][k] = Bxc[0][j][k];
      Bxc[2][j][k] = Bxc[0][j][k];
      Bzc[1][j][k] = Bzc[0][j][k];
      Bzc[2][j][k] = Bzc[0][j][k];
    }
  }
}

// Create an external field corresponding to a potential well.
void EMfields3D::setPotentialWell(Grid* grid, Collective* col)
{
  double rmin = col->getPotWell_rmin();  
  double rmax = col->getPotWell_rmax();  
  double width = rmax - rmin;

  double V0    = col->getPotWell_depth();  
  if (width == 0 or V0 == 0) return;

  double xc = col->getx_center();
  double yc = col->gety_center();
  double zc = col->getz_center();
  double width2 = width*width;


  for (int i=1; i<nxn-1; i++)
    for (int j=1; j<nyn-1; j++) 
      for (int k=1; k<nzn-1; k++) {
        double xl = grid->getXC(i,j,k) - xc;
        double yl = grid->getYC(i,j,k) - yc;
        double zl = grid->getZC(i,j,k) - zc;
        double dst;
        if (col->getCase() == "PicketFence" or col->getCase() =="InfinityMirror" ) dst = sqrt(xl*xl);
        else  dst = sqrt(xl*xl + yl*yl);

        if (dst > rmin and dst < rmax) {
          double mE = 2*V0*(dst-rmin)/width2;
          if (col->getCase() == "PicketFence" or col->getCase() =="InfinityMirror" ) {
            Ex_ext[i][j][k] = mE;
          } else {
            double alpha = atan2(yl, xl);
            Ex_ext[i][j][k] = mE*cos(alpha);
            Ey_ext[i][j][k] = mE*sin(alpha);
         }
        }
      }
}

// Create an external field due to several cylindrical grids with fix potential
void EMfields3D::setPotGridFields(Grid* grid, Collective* col)
{
  int nG = col->getNumPotGrids();
  if (nG == 0) return;
  int nZ = nG + 1;

  double* totQ = new double[nZ];
  totQ[0] = 0;
  for (int i=1; i<nG; i++) {
    double V1 = col->getPotGridPot(i-1);
    double V2 = col->getPotGridPot(i);
    double R1 = col->getPotGridRadius(i-1);
    double R2 = col->getPotGridRadius(i);
    totQ[i] = (V2-V1)*2*M_PI/log(R2/R1);
  }
  totQ[nG] = 0;

//  for (int i=1; i<nZ; i++) {
//    printf("Qtot[%d] = %g  (%g) \n", i, totQ[i], totQ[i] - totQ[i-1]);
//  }

  double xc = col->getx_center();
  double yc = col->gety_center();
  double zc = col->getz_center();

  for (int i=1; i<nxn-1; i++)
    for (int j=1; j<nyn-1; j++) 
      for (int k=1; k<nzn-1; k++) {
        double xl = grid->getXC(i,j,k) - xc;
        double yl = grid->getYC(i,j,k) - yc;
        double zl = grid->getZC(i,j,k) - zc;
        double dst;
        if (Cylindrical) dst = sqrt(xl*xl);
        else             dst = sqrt(xl*xl + zl*zl);

        for (int ii=0; ii<nZ; ii++) {
          double R = col->getPotGridRadius(ii);
          if (dst < R) {
            Ex_ext[i][j][k] += totQ[ii]/(2*M_PI*dst);
            break;
          }
        }
      }

  delete [] totQ;
}


void EMfields3D::timeAveragedRho(Grid* grid, VirtualTopology3D * vct, double ma) {
  // rho_average = (1-ma)*rho_average + ma*rho
  scale(rhoc_avg, (1-ma), nxc, nyc, nzc);
  addscale(ma, rhoc_avg, rhoc, nxc, nyc, nzc);
}


void EMfields3D::timeAveragedDivE(Grid* grid, VirtualTopology3D * vct, double ma) {
  EMfields3D::BC_E_Poisson(vct,  Ex, Ey, Ez);
  if (Cylindrical == 1) grid->divN2C_cyl(divE, Ex, Ey, Ez);
  else grid->divN2C(divE, Ex, Ey, Ez);
  // rho_average = (1-ma)*rho_average + ma*rho
  scale(divE_average, (1.0-ma), nxc, nyc, nzc);
  addscale(ma, divE_average, divE, nxc, nyc, nzc);
}


void EMfields3D::setBext_2coils(VirtualTopology3D *vct, Grid *grid, Collective *col) {
   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double blp[3];
         double a  = coilD/2.0;
         double a2 = a + a*0.50;
         double a3 = a - a*0.50;
         double xc=x_center;
         double yc=y_center;
         double zc=z_center;
         double deltax=coilSpacing/2.0;
         double deltay=coilSpacing/2.0;
         double deltaz=coilSpacing/2.0;
         double deltay2=deltay - deltay*0.4;
         double deltay3=deltay + deltay*0.4;
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);
         /*
         loopZ(blp, x, y, z, a, xc, yc, zc+deltaz, -B0z);
         Bxn[i][j][k] = blp[0];
         Byn[i][j][k] = blp[1];
         Bzn[i][j][k] = blp[2];
         loopZ(blp, x, y, z, a, xc, yc, zc-deltaz, B0z);
         Bxn[i][j][k] += blp[0];
         Byn[i][j][k] += blp[1];
         Bzn[i][j][k] += blp[2];
         loopX(blp, x, y, z, a, xc+deltax, yc, zc, -B0x);
         Bxn[i][j][k] += blp[0];
         Byn[i][j][k] += blp[1];
         Bzn[i][j][k] += blp[2];
         loopX(blp, x, y, z, a, xc-deltax, yc, zc, B0x);
         Bxn[i][j][k] += blp[0];
         Byn[i][j][k] += blp[1];
         Bzn[i][j][k] += blp[2];
         */
         loopY(blp, x, y, z, a, xc, yc+deltay, zc, -B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a, xc, yc-deltay, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         
         loopY(blp, x, y, z, a2, xc, yc+deltay2, zc, -B1y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a2, xc, yc-deltay2, zc, B1y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a3, xc, yc-deltay3, zc, B1y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a3, xc, yc+deltay3, zc, -B1y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

        //fprintf(Blog, "%f,%f,%f,%E,%E,%E\n", x, y, z, Bxn[i][j][k], Byn[i][j][k], Bzn[i][j][k]);
      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);
}

void EMfields3D::setBext_6coils(VirtualTopology3D *vct, Grid *grid, Collective *col) {

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double blp[3];
         double a=coilD/2.0;
         double xc=x_center;
         double yc=y_center;
         double zc=z_center;
         double deltax=coilSpacing/2.0;
         double deltay=coilSpacing/2.0;
         double deltaz=coilSpacing/2.0;
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);
         loopZ(blp, x, y, z, a, xc, yc, zc+deltaz, -B0z);
         Bx_ext[i][j][k] = blp[0];
         By_ext[i][j][k] = blp[1];
         Bz_ext[i][j][k] = blp[2];
         loopZ(blp, x, y, z, a, xc, yc, zc-deltaz, B0z);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopX(blp, x, y, z, a, xc+deltax, yc, zc, -B0x);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopX(blp, x, y, z, a, xc-deltax, yc, zc, B0x);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a, xc, yc+deltay, zc, -B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a, xc, yc-deltay, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);

  MPI_Barrier(MPI_COMM_WORLD);
}

void EMfields3D::setBext_PicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  double distance;

  double a  = coilD/2.0;
  double xc=x_center;
  double yc=y_center;
  double zc=z_center;
  double deltay=Ly/8.0;

  double sign;
  int numExtraCoils = 12;

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double blp[3];
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);
            
         // Extra coils at the top
         sign = 1;
         for (c = 0; c<numExtraCoils; c++) {
           loopY(blp, x, y, z, a, xc, -(c+1)*Ly/2, zc, sign*B0y);
           Bx_ext[i][j][k] += blp[0];
           By_ext[i][j][k] += blp[1];
           Bz_ext[i][j][k] += blp[2];
           sign *= -1;
         }

         // 5 coils
         loopY(blp, x, y, z, a, xc, 0, zc, -B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a, xc, Ly/2, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a, xc, 2*Ly/2, zc, -B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         // Extra coils at the bottom
         sign = 1;
         for (c = 0; c<numExtraCoils; c++) {
           loopY(blp, x, y, z, a, xc, (c + 3)*Ly/2, zc, sign*B0y);
           Bx_ext[i][j][k] += blp[0];
           By_ext[i][j][k] += blp[1];
           Bz_ext[i][j][k] += blp[2];
           sign*= -1;
         }

         // Uniform background magnetic field
         Bx_ext[i][j][k] += B1x;
         By_ext[i][j][k] += B1y;
         Bz_ext[i][j][k] += B1z;
      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);

}

void EMfields3D::setBext_ClosedPicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  double distance;

  double f1 = 1.3;
  double f2 = 3.5;;
  //double f2b = 1.75;
  double a0  = coilD/2.0;
  double a1  = a0/f1;
  double a2  = a0/f2;
  //double a2b  = a0/f2b;
  double xc=x_center;
  double yc=y_center;
  double zc=z_center;
  double deltay=Ly/8.0;

  double sign;
  int numExtraCoils = 12;

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double blp[3];
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);
            
         loopY(blp, x, y, z, a2, xc, 1.3*deltay, zc, f2*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         loopY(blp, x, y, z, a1, xc, 2*deltay, zc, -f1*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         // 3 coils
         loopY(blp, x, y, z, a0, xc, 3*deltay, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a0, xc, 4*deltay, zc, -B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a0, xc, 5*deltay, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         loopY(blp, x, y, z, a1, xc, 6*deltay, zc, -f1*B0y);
         //loopY(blp, x, y, z, a1, xc, 6*deltay, zc, -0.7*f1*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         loopY(blp, x, y, z, a2, xc, 6.7*deltay, zc, f2*B0y);
         //loopY(blp, x, y, z, a2b, xc, 6.7*deltay, zc, 0.7*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);

}

void EMfields3D::setBext_ClosedMirror(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  double distance;

  double f1 = 1.0;
  double f2 = 3.0;;
  //double f2b = 1.75;
  double a0  = coilD/2.0;
  double a1  = a0/f1;
  double a2  = a0/f2;
  //double a2b  = a0/f2b;
  double xc=x_center;
  double yc=y_center;
  double zc=z_center;
  double deltay=Ly/6.0;

  double sign;
  int numExtraCoils = 12;

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double blp[3];
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);
            
         loopY(blp, x, y, z, a2, xc, -3*deltay, zc, 2*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         loopY(blp, x, y, z, a1, xc, 0.8*deltay, zc, f1*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         // FRC coils
         loopY(blp, x, y, z, a0/4, xc, 3.0*deltay, zc, -2.5*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a1, xc, 5.2*deltay, zc, f1*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a2, xc, 9.0*deltay, zc, 2*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
/*
         loopY(blp, x, y, z, a1, xc, 6*deltay, zc, f1*B0y);
         //loopY(blp, x, y, z, a1, xc, 6*deltay, zc, -0.7*f1*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         loopY(blp, x, y, z, a2, xc, 6.7*deltay, zc, f2*B0y);
         //loopY(blp, x, y, z, a2b, xc, 6.7*deltay, zc, 0.7*B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
*/
      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);

}

void EMfields3D::setBext_Mirror(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  double distance;
   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         for (int is=0; is < ns; is++) {
           rhons[is][i][j][k] = rhoINIT[is] / FourPI;
         }
         double blp[3];
         double a=coilD/2.0;
         double xc=x_center;
         double yc=y_center;
         double zc=z_center;
         double deltax=coilSpacing/2.0;
         double deltay=coilSpacing/2.0;
         double deltaz=coilSpacing/2.0;
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);
         loopY(blp, x, y, z, a, xc, yc+deltay, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a, xc, yc-deltay, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

        //fprintf(Blog, "%f,%f,%f,%E,%E,%E\n", x, y, z, Bxn[i][j][k], Byn[i][j][k], Bzn[i][j][k]);
      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);


}
void EMfields3D::setBext_InfinityMirror(VirtualTopology3D *vct, Grid *grid, Collective *col) {
  double distance;

  double a  = coilD/2.0;
  double xc=x_center;
  double yc=y_center;
  double zc=z_center;
  double deltay=Ly/8.0;

  double sign;
  int numExtraCoils = 12;

   for (int i=0; i < nxn; i++) {
     for (int j=0; j < nyn; j++) {
       for (int k=0; k < nzn; k++) {
         double blp[3];
         double x = grid->getXN(i,j,k);
         double y = grid->getYN(i,j,k);
         double z = grid->getZN(i,j,k);
            
         // Extra coils at the top
         for (c = 0; c<numExtraCoils; c++) {
           loopY(blp, x, y, z, a, xc, -(2*c+1)*Ly/4, zc, B0y);
           Bx_ext[i][j][k] += blp[0];
           By_ext[i][j][k] += blp[1];
           Bz_ext[i][j][k] += blp[2];
         }

         // 5 coils
         loopY(blp, x, y, z, a, xc, Ly/4, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];
         loopY(blp, x, y, z, a, xc, 3*Ly/4, zc, B0y);
         Bx_ext[i][j][k] += blp[0];
         By_ext[i][j][k] += blp[1];
         Bz_ext[i][j][k] += blp[2];

         // Extra coils at the bottom
         for (c = 0; c<numExtraCoils; c++) {
           loopY(blp, x, y, z, a, xc, (2*c + 5)*Ly/4, zc, B0y);
           Bx_ext[i][j][k] += blp[0];
           By_ext[i][j][k] += blp[1];
           Bz_ext[i][j][k] += blp[2];
         }
      }
    }
  }

  // communicate ghost
  communicateNodeBC(nxn, nyn, nzn, Bx_ext, col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(nxn, nyn, nzn, By_ext, col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(nxn, nyn, nzn, Bz_ext, col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  grid->interpN2C(Bxc_ext,Bx_ext);
  grid->interpN2C(Byc_ext,By_ext);
  grid->interpN2C(Bzc_ext,Bz_ext);

}

bool EMfields3D::getPCnonzero() {
  return PCnonzero;
}

// New routines for smmoothing:
//   It avoids code duplication!
//   Edge cases: 2D and 1D
//   It uses the BC of the electric field
void EMfields3D::applySmoothing(double*** data, int nx, int ny, int nz, VirtualTopology3D * vct, Collective *col, int dir, double value )
{
  int bc[6];
  if (dir == 0)      for (int i=0; i<6; i++) bc[i] = col->bcEx[i];
  else if (dir == 1) for (int i=0; i<6; i++) bc[i] = col->bcEy[i];
  else if (dir == 2) for (int i=0; i<6; i++) bc[i] = col->bcEz[i];


  if (value != 1.0) {
    double ***temp = newArr3(double, nx, ny, nz);
    for (int icount = 1; icount < Nvolte + 1; icount++) {
      double alpha;
      communicateNodeBoxStencilBC(nx, ny, nz, data, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);

      if (Cylindrical == 1) {
        if (xStart == 0) {
          for (int j = 0; j < ny ; j++)
            for (int k = 0; k < nz ; k++) {
              if (dir == 0)      data[0][j][k] = -data[2][j][k];
              else if (dir == 1) data[0][j][k] = data[2][j][k];
              else if (dir == 2) data[0][j][k] = -data[2][j][k];
            }
        }
      }

      if (col->getNdim() == 1) {  // 1D: smoothing only in the x 
        double alpha = (1.0 - value) / 2;
        for (int i = 1; i < nx - 1; i++)
          for (int j = 1; j < ny - 1; j++)
            for (int k = 1; k < nzn - 1; k++)
              temp[i][j][k] = value * data[i][j][k] + alpha * (data[i - 1][j][k] + data[i + 1][j][k]);

        for (int i = 1; i < nxn - 1; i++)
          for (int j = 1; j < nyn - 1; j++)
            for (int k = 1; k < nzn - 1; k++)
              data[i][j][k] = temp[i][0][0];

      } else if (col->getNdim() == 2) { // 2D: smoothing only in x and y
        double alpha = (1.0 - value) / 4;
        for (int i = 1; i < nx - 1; i++)
          for (int j = 1; j < ny - 1; j++)
            for (int k = 1; k < nzn - 1; k++)
              temp[i][j][k] = value * data[i][j][k] + alpha * (data[i - 1][j][k] + data[i + 1][j][k] +
                                                               data[i][j - 1][k] + data[i][j + 1][k]);
        for (int i = 1; i < nxn - 1; i++)
          for (int j = 1; j < nyn - 1; j++)
            for (int k = 1; k < nzn - 1; k++)
              data[i][j][k] = temp[i][j][k];

      } else { // 3D: smoothing only in x and y
        double alpha = (1.0 - value) / 6;
        for (int i = 1; i < nx - 1; i++)
          for (int j = 1; j < ny - 1; j++)
            for (int k = 1; k < nz - 1; k++) 
              temp[i][j][k] = value * data[i][j][k] + alpha * (data[i - 1][j][k] + data[i + 1][j][k] +
                                                               data[i][j - 1][k] + data[i][j + 1][k] +
                                                               data[i][j][k - 1] + data[i][j][k + 1]);
        for (int i = 1; i < nxn - 1; i++)
          for (int j = 1; j < nyn - 1; j++)
            for (int k = 1; k < nzn - 1; k++)
              data[i][j][k] = temp[i][j][k];
      }
    }
    delArr3(temp, nxn, nyn);
  }
}

// New smoothing technique: smooth each direction independently
void EMfields3D::applySmoothing_dir(double*** data, int nx, int ny, int nz, VirtualTopology3D * vct, Collective *col, int dir, double value)
{
  int bc[6];
  if (dir == 0)      for (int i=0; i<6; i++) bc[i] = col->bcEx[i];
  else if (dir == 1) for (int i=0; i<6; i++) bc[i] = col->bcEy[i];
  else if (dir == 2) for (int i=0; i<6; i++) bc[i] = col->bcEz[i];


  if (value != 1.0) {
    double ***temp = newArr3(double, nx, ny, nz);
    communicateNodeBC(nx, ny, nz, data, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);

    for (int icount = 1; icount < Nvolte + 1; icount++) {

      // New way without too many comms
      for (int i = 1; i < nx - 1; i++)
        for (int j = 1; j < ny - 1; j++)
          for (int k = 1; k < nzn - 1; k++)
            temp[i][j][k] = 0.015625 * (8.0*data[i][j][k]
                                      + 4.0*(data[i-1][j][k] + data[i+1][j][k] + data[i][j-1][k] + data[i][j+1][k] + data[i][j][k-1] + data[i][j][k+1]) // faces
                                      + 2.0*(  data[i-1][j-1][k] + data[i+1][j-1][k] + data[i-1][j+1][k] + data[i+1][j+1][k]
                                             + data[i-1][j][k-1] + data[i+1][j][k-1] + data[i][j-1][k-1] + data[i][j+1][k-1]
                                             + data[i-1][j][k+1] + data[i+1][j][k+1] + data[i][j-1][k+1] + data[i][j+1][k+1]) // edges
                                      + 1.0*(  data[i-1][j-1][k-1] + data[i+1][j-1][k-1] + data[i-1][j+1][k-1] + data[i+1][j+1][k-1]
                                             + data[i-1][j-1][k+1] + data[i+1][j-1][k+1] + data[i-1][j+1][k+1] + data[i+1][j+1][k+1])); // corners

      for (int i = 1; i < nxn - 1; i++)
        for (int j = 1; j < nyn - 1; j++)
          for (int k = 1; k < nzn - 1; k++)
            data[i][j][k] = temp[i][j][k];
      communicateNodeBC(nx, ny, nz, data, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);


      // Old way with many comms
//      communicateNodeBoxStencilBC(nx, ny, nz, data, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);
//
//      if (Cylindrical == 1) {
//        if (xStart == 0) {
//          for (int j = 0; j < ny ; j++)
//            for (int k = 0; k < nz ; k++) {
//              if (dir == 0)      data[0][j][k] = -data[2][j][k];
//              else if (dir == 1) data[0][j][k] = data[2][j][k];
//              else if (dir == 2) data[0][j][k] = -data[2][j][k];
//            }
//        }
//      }
//      double alpha = (1.0 - value) / 2;
//      // X direction: data -> tmp
//      for (int i = 1; i < nxn - 1; i++)
//        for (int j = 1; j < nyn - 1; j++)
//          for (int k = 1; k < nzn - 1; k++)
//            temp[i][j][k] = value*data[i][j][k] + alpha*(data[i-1][j][k] + data[i+1][j][k]);
//
//      communicateNodeBC(nx, ny, nz, temp, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);
//
//      // Y direction: tmp -> data
//      for (int i = 1; i < nxn - 1; i++)
//        for (int j = 1; j < nyn - 1; j++)
//          for (int k = 1; k < nzn - 1; k++)
//            data[i][j][k] = value*temp[i][j][k] + alpha*(temp[i][j-1][k] + temp[i][j+1][k]);
//
//      communicateNodeBC(nx, ny, nz, data, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);
//
//      // Z direction: data -> tmp
//      for (int i = 1; i < nxn - 1; i++)
//        for (int j = 1; j < nyn - 1; j++)
//          for (int k = 1; k < nzn - 1; k++) 
//            temp[i][j][k] = value*data[i][j][k] + alpha*(data[i][j][k-1] + data[i][j][k+1]);
//
//      communicateNodeBC(nx, ny, nz, temp, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);
//
//      // tmp -> data
//      for (int i = 1; i < nxn - 1; i++)
//        for (int j = 1; j < nyn - 1; j++)
//          for (int k = 1; k < nzn - 1; k++) 
//            data[i][j][k] = temp[i][j][k];
//      communicateNodeBC(nx, ny, nz, data, bc[0],bc[1],bc[2],bc[3],bc[4],bc[5], vct);
    }
    delArr3(temp, nxn, nyn);
  }
}
void EMfields3D::applySmoothing(double*** d1, double*** d2, double*** d3, int nx, int ny, int nz, VirtualTopology3D * vct, Collective *col) {
  int cycle = col->getCurrent_cycle();
  int sm_cycle = col->getSmoothCycle();
  double smooth = col->getSmooth();
  if (sm_cycle > 0 and cycle % sm_cycle == 0) {
    if (col->getSmoothType() == "directional") {
      // Directional: smooth first in x, then in y and then in z. (2 neighbours)
      applySmoothing_dir(d1, nx, ny, nz, vct, col, 0, smooth);
      applySmoothing_dir(d2, nx, ny, nz, vct, col, 1, smooth);
      applySmoothing_dir(d3, nx, ny, nz, vct, col, 2, smooth);
    } else {
      // Default: average with all the neighbours (6 neighbours in 3D, 4 in 2D and 2 in 1D)
      applySmoothing(d1, nx, ny, nz, vct, col, 0, smooth);
      applySmoothing(d2, nx, ny, nz, vct, col, 1, smooth);
      applySmoothing(d3, nx, ny, nz, vct, col, 2, smooth);
    }
  }
}

void EMfields3D::setRS() {
  eq(rhons_rs, rhons, nxn, nyn, nzn, ns);
  eq(rhocs_rs, rhocs, nxc, nyc, nzc, ns);
  eq(Jxs_rs, Jxs, nxn, nyn, nzn, ns);
  eq(Jys_rs, Jys, nxn, nyn, nzn, ns);
  eq(Jzs_rs, Jzs, nxn, nyn, nzn, ns);
  eq(pXXsn_rs, pXXsn, nxn, nyn, nzn, ns);
  eq(pYYsn_rs, pYYsn, nxn, nyn, nzn, ns);
  eq(pZZsn_rs, pZZsn, nxn, nyn, nzn, ns);
}

/* Rescales fields, intended to be used after restart with solinit, rescaling the magnetic fields by the value in the input file  */
void EMfields3D::RescaleFields(Grid *grid, Collective* col) {

  scale(Bxn, B0x, nxn, nyn, nzn);
  scale(Byn, B0y, nxn, nyn, nzn);
  scale(Bzn, B0z, nxn, nyn, nzn);

  scale(Bxc, B0x, nxc, nyc, nzc);
  scale(Byc, B0y, nxc, nyc, nzc);
  scale(Bzc, B0z, nxc, nyc, nzc);
}

/*! Calculate MU dot using mass matrix (vectX, vectY, vectZ) */
void EMfields3D::MUdot_mm(double ***MUdotX, double ***MUdotY, double ***MUdotZ, double ***tempX, double ***tempY, double ***tempZ,double ***vectX, double ***vectY, double ***vectZ, Grid * grid) {
  double beta, edotb, omcx, omcy, omcz, denom;
  eqValue(0.0, MUdotX, nxn, nyn, nzn);
  eqValue(0.0, MUdotY, nxn, nyn, nzn);
  eqValue(0.0, MUdotZ, nxn, nyn, nzn);

  for (int is = 0; is < ns; is++) {
    eqValue(0.0, tempX, nxn, nyn, nzn);
    eqValue(0.0, tempY, nxn, nyn, nzn);
    eqValue(0.0, tempZ, nxn, nyn, nzn);
    beta = .5 * qom[is] * dt / c;
    for (int i = 0; i < nxn ; i++)
      for (int j = 0; j < nyn ; j++)
        for (int k = 0; k < nzn ; k++) {
          omcx = beta * (Bxn[i][j][k] + Fext*Bx_ext[i][j][k]);
          omcy = beta * (Byn[i][j][k] + Fext*By_ext[i][j][k]);
          omcz = beta * (Bzn[i][j][k] + Fext*Bz_ext[i][j][k]);
          edotb = vectX[i][j][k] * omcx + vectY[i][j][k] * omcy + vectZ[i][j][k] * omcz;
          denom = FourPI / 2 * delt * dt / c * qom[is] * rhons[is][i][j][k] / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
          //denom = FourPI / 2 * delt * dt / c   / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
          tempX[i][j][k] = (vectX[i][j][k] + (vectY[i][j][k] * omcz - vectZ[i][j][k] * omcy + edotb * omcx)) * denom;
          tempY[i][j][k] = (vectY[i][j][k] + (vectZ[i][j][k] * omcx - vectX[i][j][k] * omcz + edotb * omcy)) * denom;
          tempZ[i][j][k] = (vectZ[i][j][k] + (vectX[i][j][k] * omcy - vectY[i][j][k] * omcx + edotb * omcz)) * denom;
        }

    for (int i = 1; i < nxn - 1; i++)
      for (int j = 1; j < nyn - 1; j++)
        for (int k = 1; k < nzn - 1; k++)
          for (int ix = -1; ix < 2; ix++)
            for (int iy = -1; iy < 2; iy++)
              for (int iz = -1; iz < 2; iz++) {
                MUdotX[i][j][k] += tempX[i + ix][j + iy][k + iz] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
                MUdotY[i][j][k] += tempY[i + ix][j + iy][k + iz] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
                MUdotZ[i][j][k] += tempZ[i + ix][j + iy][k + iz] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
  
                //MUdotX[i][j][k] += tempX[i + ix][j + iy][k + iz] * qom[is] * rhons[is][i+ix][j+iy][k+iz] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
                //MUdotY[i][j][k] += tempY[i + ix][j + iy][k + iz] * qom[is] * rhons[is][i+ix][j+iy][k+iz] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
                //MUdotZ[i][j][k] += tempZ[i + ix][j + iy][k + iz] * qom[is] * rhons[is][i+ix][j+iy][k+iz] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
  
                //MUdotX[i][j][k] += tempX[i + ix][j + iy][k + iz] * qom[is] * rhons[is][i][j][k] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
               //MUdotY[i][j][k] += tempY[i + ix][j + iy][k + iz] * qom[is] * rhons[is][i][j][k] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
               //MUdotZ[i][j][k] += tempZ[i + ix][j + iy][k + iz] * qom[is] * rhons[is][i][j][k] * mass_matrix[ix+1]  * mass_matrix[iy+1]* mass_matrix[iz+1];
  
              }
  }
}

// Update external fields depending on case
void EMfields3D::updateExternalFields(VirtualTopology3D* vct, Grid * grid, Collective * col, int cycle) {

  if (case_run == "Shock1D_DoublePiston") {
    // Strong external Bz and E given by -v_piston x B
    //
    // Custom parameters from input file:
    // param_1 = v_piston_smallx (speed of piston towards smaller x)
    // param_2 = v_piston_largex (speed of piston towards larger x)
    // param_3 = B_piston/B0 (ratio of piston magnetic field to background magnetic field)
    // param_4 = Lstop_smallx (stopping distance for piston towards smaller x)
    // param_5 = Lstop_largex (stopping distance for piston towards larger x)
    //
    // Alternatively, provide 3 parameters and assume both pistons are identical 
    // param_1 = v_piston_smallx = v_piston_largex
    // param_2 = B_piston/B0 
    // param_3 = Lstop_smallx = Lstop_largex

    double vp_smallx, vp_largex, Brat, Lstop_smallx, Lstop_largex;

    if (nparam == 5){
      vp_smallx = input_param[0];
      vp_largex = input_param[1];
      Brat      = input_param[2];
      Lstop_smallx = min(input_param[3], vp_smallx * double(cycle) * dt);
      Lstop_largex = min(input_param[4], vp_largex * double(cycle) * dt);
    }
    else{
	// If nparam == 3, assume both pistons are identical 
        vp_smallx    = vp_largex = input_param[0];
	Brat         = input_param[1];
	Lstop_smallx = Lstop_largex = min(input_param[2], vp_smallx * double(cycle) * dt);
    }

    double Bp = Brat * sqrt(B0x * B0x + B0y * B0y + B0z * B0z);
    
    for (int i = 0; i < nxn; i++)
        for (int j = 0; j < nyn; j++)
            for (int k = 0; k < nzn; k++) {
              double xd  = grid->getXN(i, j, k) - Lx / 2.0;

              if (xd < 0 && xd >= -Lstop_smallx) {
                Bz_ext[i][j][k] = Bp;
                Ey_ext[i][j][k] = -1 * (vp_smallx * Bp);
              } 
	      else if (xd >= 0 && xd <= Lstop_largex) {
                Bz_ext[i][j][k] = Bp;
                Ey_ext[i][j][k] =  (vp_largex * Bp);
              }
          }
  }
  else if (case_run == "LangevinAntenna") {

    // custom parameters from input file:
    double A0     = input_param[0]; // amplitude
    double omega0 = input_param[1]; // frequency
    double gamma0 = input_param[2]; // decorrelation
    int    Nk     = (int) input_param[3]; // number of driving modes

    // Other variables
    std::complex<double> wa(omega0,gamma0);
    std::complex<double> ione(0.,1); // Imaginary unit
    double sigma = A0*sqrt(12.*fabs(gamma0)/dt);

    // modes (ASSUMES Nk>0 !!!)
    double kx[Nk];
    double ky[Nk];
    double kz[Nk];
    kx[0]=1.;  ky[0]=0.;  kz[0]=1.;
    if (Nk>1) {kx[1]=1.;  ky[1]=0.;  kz[1]=-1.;} 
    if (Nk>2) {kx[2]=0.;  ky[2]=1.;  kz[2]=1.;}
    if (Nk>3) {kx[3]=0.;  ky[3]=1.;  kz[3]=-1;}
    if (Nk>4) {kx[4]=-1.; ky[4]=0.;  kz[4]=1.;}
    if (Nk>5) {kx[5]=-1.; ky[5]=0.;  kz[5]=-1;}
    if (Nk>6) {kx[6]=0.;  ky[6]=-1;  kz[6]=1.;}
    if (Nk>7) {kx[7]=0.;  ky[7]=-1.; kz[7]=-1;}
    for (int nn=0; nn<Nk; nn++) {kx[nn] *= 2.*M_PI/Lx; ky[nn] *= 2.*M_PI/Ly; kz[nn] *= 2.*M_PI/Lz;} 

    long long seed; 
    if (cycle==1) { // TODO: check that the first cycle is really cycle==0 
      seed = 12345; // ALL PROCS AND SPECIES WITH SAME SEED
      srand(seed);
      srand48(seed);

      // Initialize an
      for (int nn=0; nn<Nk; nn++) {
        //double phi = 2.*M_PI*double(Drand48(seed)); // Random phase between 0 and 2*pi
        double phi = 2.*M_PI*(rand()/(double) RAND_MAX); // Random phase between 0 and 2*pi
        an[nn] = A0*std::exp(ione*phi);
      }
    }


    if (cycle>1) { // Evolve complex amplitude
      for (int nn=0; nn<Nk; nn++) {
//        double v = double(Drand48(seed))-0.5;
//        double w = double(Drand48(seed))-0.5;
        double v = rand()/(double) RAND_MAX - 0.5;
        double w = rand()/(double) RAND_MAX - 0.5;
        std::complex<double> Fa(sigma*v,sigma*w);
        an[nn] = an[nn]*std::exp(-ione*wa*dt) + Fa*dt;
//if (vct->getCartesian_rank() == 0 && nn==0) cout << an[0] << endl;
//        an[nn] = an[nn] - ione*wa*an[nn]*dt + Fa*dt;
//if (vct->getCartesian_rank() == 0 && nn==0) cout << -ione*wa*an[0]*dt+Fa*dt << endl;
//if (vct->getCartesian_rank() == 0 && nn==0) cout << an[0] << endl;
      }
    }

    // Compute external current
    for (int i=0; i < nxn; i++)
      for (int j=0; j < nyn; j++)
        for (int k=0; k < nzn; k++) {
          double xd = grid->getXN(i,j,k);
          double yd = grid->getYN(i,j,k);
          double zd = grid->getZN(i,j,k);
          Jx_ext[i][j][k] = 0.;
          Jy_ext[i][j][k] = 0.;
          Jz_ext[i][j][k] = 0.;

          for (int nn=0; nn<Nk; nn++) {
            double kdotx = (kx[nn]*xd + ky[nn]*yd + kz[nn]*zd);
            double ksq = kx[nn]*kx[nn]+ky[nn]*ky[nn]+kz[nn]*kz[nn];
            if (ky[nn]==0.) Jx_ext[i][j][k] += -kz[nn]/kx[nn]*c/(4.*M_PI)*real(an[nn]*ksq*std::exp(ione*kdotx));
            if (kx[nn]==0.) Jy_ext[i][j][k] += -kz[nn]/ky[nn]*c/(4.*M_PI)*real(an[nn]*ksq*std::exp(ione*kdotx));
            Jz_ext[i][j][k] += -c/(4.*M_PI)*real(-an[nn]*ksq*std::exp(ione*kdotx));
          }
        }      

// PRINT COMPLEX COEFFICIENTS
//    if (vct->getCartesian_rank() == 0) {
//      string ann = col->getSaveDirName() + "/an.txt";
//      FILE* fd = fopen(ann.c_str(),"a");
//      if (cycle <= 1) {
//        fprintf(fd,"cycle 0 1 2 3 4 5 6 7\n");
//      }
//      fprintf(fd,"%5d", cycle);
//      for (int nn=0; nn<Nk; nn++) {
//        if (std::imag(an[nn])>0.0) fprintf(fd, " %.15f+%.15fj", std::real(an[nn]), std::imag(an[nn]));
//        else                       fprintf(fd, " %.15f-%.15fj", std::real(an[nn]), fabs(std::imag(an[nn])));
//      }
//      fprintf(fd,"\n");
//      fclose(fd);
//    }

  } // END OF LANGEVIN ANTENNA

}

// Update external forces depending on case
void EMfields3D::updateParticleExternalForces(VirtualTopology3D* vct, Grid * grid, Collective * col, int cycle) {    

  if (case_run == "ForcedDynamo") {
    // Acceleration on particles (MASS-INDEPENDENT!)
    // custom parameters from input file:
    double urms    = input_param[0]; // rms velocity of fluctuations
    double gammaf  = input_param[1]; // decorrelation factor * tnl
    double zeta    = input_param[2]; // zeta=0 -> compressible, zeta=1 -> incompressible
    double alpha_1 = input_param[3]; // strength of random kick
    double alpha_2 = input_param[4]; // strength of kick at t=0

    // Derived parameters
    double tnl = (Lx/(2.0*M_PI))/urms;
    double gamma_c = gammaf/tnl;
    double Pk = alpha_1/((1.0-zeta)*(1.0-zeta)+2.0*zeta*zeta);

    // Modes
    double k0 = 2.0*M_PI/Lx;
    double kkv[6][3], kk[6][3];
    kkv[0][0] = 1.; kkv[0][1] = 0.; kkv[0][2] = 0.;
    kkv[1][0] = -1.; kkv[1][1] = 0.; kkv[1][2] = 0.;
    kkv[2][0] = 0.; kkv[2][1] = 1.; kkv[2][2] = 0.;
    kkv[3][0] = 0.; kkv[3][1] = -1.; kkv[3][2] = 0.;
    kkv[4][0] = 0.; kkv[4][1] = 0.; kkv[4][2] = 1.;
    kkv[5][0] = 0.; kkv[5][1] = 0.; kkv[5][2] = -1.;
    for (int ii=0; ii<6; ii++)
      for (int jj=0; jj<3; jj++)
        kk[ii][jj] = kkv[ii][jj]*k0;

    std::complex<double> dW[6][3];
    if (cycle==1) { // TODO: check that the first cycle is really cycle==0 
      long long seed = 12345; // ALL PROCS AND SPECIES WITH SAME SEED
      srand(seed);
      srand48(seed);

      // Initialize Fourier modes and random numbers
      for (int ii=0; ii<6; ii++)
        for (int jj=0; jj<3; jj++) {
          aaFourier[ii][jj] = std::complex<double>(0.0, 0.0);
          //dW[ii][jj] =  (rand() / (double) RAND_MAX) - 0.5 + 1i*((rand() / (double) RAND_MAX) - 0.5);
            dW[ii][jj] = std::complex<double>((rand() / (double) RAND_MAX) - 0.5, ((rand() / (double) RAND_MAX) - 0.5));
          daaF[ii][jj] = std::complex<double>(0.0, 0.0);
         }

      for (int jj=0; jj<3; jj++) 
        for (int ii=0; ii<6; ii++) { // cycle on components
          std::complex<double> ksum = std::complex<double>(0.0, 0.0);
          for (int nm=0; nm<3; nm++) ksum += kkv[ii][nm]*dW[ii][nm];
          aaFourier[ii][jj] += (1.0-zeta)*ksum*kkv[ii][jj]; // compressible
          aaFourier[ii][jj] += zeta*(dW[ii][jj]-ksum*kkv[ii][jj]); // incompressible
        }

      for (int ii=0; ii<6; ii++) {
        double modaaF = sqrt(pow(std::abs(aaFourier[ii][0]),2.0) + 
                             pow(std::abs(aaFourier[ii][1]),2.0) +
                             pow(std::abs(aaFourier[ii][2]),2.0));
        for (int jj=0; jj<3; jj++) {
          aaFourier[ii][jj] *= alpha_2/modaaF;
        }
      }
    } // End initialization of quantities

    if (cycle>1) { // If not at initial state, evolve aaFourier
/////////// TODO: IMPLEMENT RESTART 
      // Initialize stuff
//      std::complex<double> daaF[6][3];
      std::complex<double> TkdW[6][3];
      for (int ii=0; ii<6; ii++)
        for (int jj=0; jj<3; jj++) { 
          //dW[ii][jj] = (rand() / (double) RAND_MAX) - 0.5 + 1i*((rand() / (double) RAND_MAX) - 0.5);
            dW[ii][jj] = std::complex<double>((rand() / (double) RAND_MAX) - 0.5, ((rand() / (double) RAND_MAX) - 0.5));
          TkdW[ii][jj] = std::complex<double>(0.0, 0.0);
          daaF[ii][jj] = std::complex<double>(0.0, 0.0);
        }
    
      // Build daaF
      for (int jj=0; jj<3; jj++) 
        for (int ii=0; ii<6; ii++) { // cycle on components
          std::complex<double> ksum = std::complex<double>(0.0, 0.0);
          for (int nm=0; nm<3; nm++) ksum += kkv[ii][nm]*dW[ii][nm];
          TkdW[ii][jj] += (1.0-zeta)*ksum*kkv[ii][jj]; // compressible
          TkdW[ii][jj] += zeta*(dW[ii][jj]-ksum*kkv[ii][jj]); // incompressible
          daaF[ii][jj] -= gamma_c*dt*aaFourier[ii][jj];
          daaF[ii][jj] += std::sqrt(gamma_c*Pk)*TkdW[ii][jj];
        }

//      cout << gamma_c*dt*aaFourier[3][2] << " " << std::sqrt(gamma_c*Pk)*TkdW[3][2] << " " << daaF[3][2] << endl;

      // Update aaFourier
      for (int jj=0; jj<3; jj++) 
        for (int ii=0; ii<6; ii++)
          aaFourier[ii][jj] += daaF[ii][jj];
    }
   
//    for (int i=0; i < nxn; i++)
//      for (int j=0; j < nyn; j++)
//        for (int k=0; k < nzn; k++) {
//          double xd = grid->getXN(i,j,k);
//          double yd = grid->getYN(i,j,k);
//          double zd = grid->getZN(i,j,k);
//
//          // Initialize complex acceleration
//          std::complex<double> ac[3];
//          for (int nn=0; nn<3; nn++) ac[nn] = 0.0 + 0.0i;
//          // Compute complex acc from aaFourier
//          for (int nn=0; nn<3; nn++)
//            for (int mm=0; mm<6; mm++) {
//              double kdotx = kk[mm][0]*xd + kk[mm][1]*yd + kk[mm][2]*zd;        
//              ac[nn] += aaFourier[mm][nn]*(std::cos(kdotx)+1i*std::sin(kdotx));
//            }
//          // Store real acceleration
//          Fpextx[i][j][k] = std::real(ac[0]);
//          Fpexty[i][j][k] = std::real(ac[1]);
//          Fpextz[i][j][k] = std::real(ac[2]);
//        }

//    // Print aaFourier coefficients
//    if (vct->getCartesian_rank() == 0) {
//      string aaF = col->getSaveDirName() + "/aaF.txt";
//      FILE* fd = fopen(aaF.c_str(),"a");
//      if (cycle <= 1) {
//        fprintf(fd,"cycle [0][0] [0][1] [0][2] [1][0] [1][1] [1][2] [2][0] [2][1] [2][2] [3][0] [3][1] [3][2] [4][0] [4][1] [4][2] [5][0] [5][1] [5][2]\n");
//      }
//      fprintf(fd,"%5d", cycle);
//      for (int ii=0; ii<6; ii++)
//        for (int jj=0; jj<3; jj++) {
//          if (std::imag(aaFourier[ii][jj])>0.0) fprintf(fd, " %.15f+%.15fj",
//               std::real(aaFourier[ii][jj]), std::imag(aaFourier[ii][jj]));
//          else fprintf(fd, " %.15f-%.15fj", 
//               std::real(aaFourier[ii][jj]), fabs(std::imag(aaFourier[ii][jj])));
//        }
//      fprintf(fd,"\n");
//      fclose(fd);
//    }
  } // End ForcedDynamo case

}
