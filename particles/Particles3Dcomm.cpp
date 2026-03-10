/*******************************************************************************************
  Particles3Dcomm.cpp  -  Class for particles of the same species, in a 2D space and 3component velocity
  -------------------
developers: Stefano Markidis, Giovanni Lapenta.
 ********************************************************************************************/

#include <iostream>
#include <iomanip>
#include <sstream>
#include <string>
#include <fstream>
#include <math.h>
#include "VirtualTopology3D.h"
#include "VCtopology3D.h"
#include "Collective.h"
#include "ComParticles3D.h"
#include "Alloc.h"
#include "Basic.h"
#include "BcParticles.h"
#include "Grid3DCU.h"
#include "EMfields3D.h"
#include "MPIdata.h"

#include "Particles3Dcomm.h"
//#include "Memory.h"

#include "hdf5.h"
#include <vector>
#include <complex>

using std::cout;
using std::cerr;
using std::endl;

#define min(a,b) (((a)<(b))?(a):(b));
#define max(a,b) (((a)>(b))?(a):(b));
#define MIN_VAL   1E-32

#include "MyClock.h"
extern MyClock *clocks;

/**
 * 
 * Class for particles of the same species, in a 2D space and 3component velocity
 * @date Fri Jun 4 2007
 * @author Stefano Markidis, Giovanni Lapenta
 * @version 2.0
 *
 */

/** constructor */
Particles3Dcomm::Particles3Dcomm() {
  // see allocate(int species, Collective* col, VirtualTopology3D* vct, Grid* grid)
  
}

/** deallocate particles */
Particles3Dcomm::~Particles3Dcomm() {
  delete[]x;
  delete[]y;
  delete[]z;
  delete[]u;
  delete[]v;
  delete[]w;
  delete[]q;
  if (partEx != 0x0) delete[]partEx;
  if (partEy != 0x0) delete[]partEy;
  if (partEz != 0x0) delete[]partEz;
  if (partBx != 0x0) delete[]partBx;
  if (partBy != 0x0) delete[]partBy;
  if (partBz != 0x0) delete[]partBz;
  if (qd != 0x0) delete[]qd;
  if (xd != 0x0) delete[]xd;
  if (yd != 0x0) delete[]yd;
  if (zd != 0x0) delete[]zd;
  if (ud != 0x0) delete[]ud;
  if (vd != 0x0) delete[]vd;
  if (wd != 0x0) delete[]wd;

  // deallocate buffers
  delete[]b_X_RIGHT;
  delete[]b_X_LEFT;
  delete[]b_Y_RIGHT;
  delete[]b_Y_LEFT;
  delete[]b_Z_RIGHT;
  delete[]b_Z_LEFT;
}
/** constructors fo a single species*/
void Particles3Dcomm::allocate(bool test, int species, long long initnpmax, Collective * col, VirtualTopology3D * vct, Grid * grid) {
  rank = vct->getCartesian_rank();

  /* initialize random generator with different seed on different processor */
  //long long seed = (vct->getCartesian_rank() + 1)*20 + species;
  //srand(seed);
  //srand48(seed);


  // info from collectiveIO
  ns = species;
  testpart = test;
  if (test) {
    npcel = col->getTP_Npcel(species);
    npcelx = col->getTP_Npcelx(species);
    npcely = col->getTP_Npcely(species);
    npcelz = col->getTP_Npcelz(species);
    qom = col->getTP_QOM(species);
    uth = col->getTP_Uth(species);
    vth = col->getTP_Vth(species);
    wth = col->getTP_Wth(species);
    u0 = col->getTP_U0(species);
    v0 = col->getTP_V0(species);
    w0 = col->getTP_W0(species);
    rhoINIT   = col->getRHOinit(species);
    rhoINJECT = col->getRHOinject(species);
    TrackParticleID = 1;
  } else {
    npcel = col->getNpcel(species);
    npcelx = col->getNpcelx(species);
    npcely = col->getNpcely(species);
    npcelz = col->getNpcelz(species);
    npcelx_inj = col->getNpcelx_inj(species);
    npcely_inj = col->getNpcely_inj(species);
    npcelz_inj = col->getNpcelz_inj(species);
    npcel_inj = npcelx_inj*npcely_inj*npcelz_inj;
    qom = col->getQOM(species);
    uth = col->getUth(species);
    vth = col->getVth(species);
    wth = col->getWth(species);
    u0 = col->getU0(species);
    v0 = col->getV0(species);
    w0 = col->getW0(species);
    rhoINIT   = col->getRHOinit(species);
    rhoINJECT = col->getRHOinject(species);
    TrackParticleID = col->getTrackParticleID(species);
    k_kappa = col->getK_Kappa(species);
    distr_type = col->getDistrSpec(species);
  }

  npTracked = 0,
  dt = col->getDt();
  Lx = col->getLx();
  Ly = col->getLy();
  Lz = col->getLz();
  dx = grid->getDX();
  dy = grid->getDY();
  dz = grid->getDZ();
  nxn = grid->getNXN();
  nyn = grid->getNYN();
  nzn = grid->getNZN();
  invVOL = 1.0/(dx*dy*dz);
  delta = col->getDelta();

  Gravity = col->getGravity();

  // Custom parameters
  nparam = col->getNparam();
  if (nparam>0) {
    input_param = new double[nparam];
    for (int ip=0; ip<nparam; ip++) input_param[ip] = col->getInputParam(ip);
  }

  ParticlesDownsampleFactor = col->getParticlesDownsampleFactor();

  c = col->getC();

  ChargeConserving = col->getChargeConserving();
  SymmetricParticles = col->getSymmetricParticles();
  Relativistic = col->getRelativistic();
  RelPusher = col->getRelativisticPusher();

  if (TrackParticleID)
    nVar = 9;
  else
    nVar = 7;

  if (testpart) nVar += 6;

  // This if is necessary to restart with H5hut-io
  if (initnpmax==0){
    nop   = 0;
  } else {
    nop   = initnpmax;
  }
  long ncproc = int(col->getNxc()/col->getXLEN()) *
                int(col->getNyc()/col->getYLEN()) *
                int(col->getNzc()/col->getZLEN());
  npmax = ncproc * npcel * col->getNpMaxNpRatio();


  if (!test && col->getMemPartGb() != -1) {
		double memGb = col->getMemPartGb();
		double mem = memGb*(1000*1024*1024)/col->getNs();
		double szpp = sizeof(double)*(nVar + 0.05*nVar*6/col->getNpMaxNpRatio());
		double npmax_0 = mem/szpp;
		//printf ("With %g Gb I can use %.0f particles\n", memGb, npmax_0);
		if (vct->getCartesian_rank() == 0) {
            printf("\nWARNING: particle memory set in the input file (%.3f Gb). The total memory allocated might not be big enough for holding all the particles"
                   "(npcelx * npcely * npcelz * number of cells)\n\n",memGb);
    }
		npmax = (long long) npmax_0;
  }

  // info for mover
  NiterMover = col->getNiterMover();
  CFL_Particle = col->getCFL_Particle();
  // velocity of the injection from the wall
  Vinj = col->getVinj(ns);
  Ninj = col->getRHOinject(species);
  // info from Grid
  xstart = grid->getXstart();
  xend = grid->getXend();
  ystart = grid->getYstart();
  yend = grid->getYend();
  zstart = grid->getZstart();
  zend = grid->getZend();

  // info from VirtualTopology3D
  cVERBOSE = vct->getcVERBOSE();
  Cylindrical = col->getCylindrical();
  ndim = col->getNdim();

  Lagrangian = col->getLagrangian();
  u_bulk = col->getUbulk();
  v_bulk = col->getVbulk();
  w_bulk = col->getWbulk();

  // boundary condition for particles
  bcPfaceXright = col->getBcPfaceXright();
  bcPfaceXleft = col->getBcPfaceXleft();
  bcPfaceYright = col->getBcPfaceYright();
  bcPfaceYleft = col->getBcPfaceYleft();
  bcPfaceXright = col->getBcPfaceXright();
  bcPfaceXleft = col->getBcPfaceXleft();
  bcPfaceYright = col->getBcPfaceYright();
  bcPfaceYleft = col->getBcPfaceYleft();
  bcPfaceZright = col->getBcPfaceZright();
  bcPfaceZleft = col->getBcPfaceZleft();
  // //////////////////////////////////////////////////////////////
  // ////////////// ALLOCATE ARRAYS /////////////////////////
  // //////////////////////////////////////////////////////////////
  // BUFFERS
  // the buffer size should be decided depending on number of particles
  buffer_size = (int) (.05 * npmax * nVar + 1); // max: 5% of the particles in the processors is going out
  buffer_size_small = (int) (.01 * npmax * nVar + 1); // max 1% not resizable 

  if (vct->getCartesian_rank() == 0) {
    long long memreq = (npmax*nVar + buffer_size*6);
    memreq *= sizeof(double);
    printf("---------------------------------------------------\n"
					 " Species %d:\n"
					 "   Maximum number of particles per process: %ld\n"
           "   Memory needed for the particles: %.3f Mb/process\n"
           "---------------------------------------------------\n",species, npmax, ((double) memreq)/(1024*1024));
  }

  //double vm1, res1, vm0, res0;
  //process_mem_usage(vm0, res0);

  // positions
  x = new double[npmax];
  y = new double[npmax];
  z = new double[npmax];
  // velocities
  u = new double[npmax];
  v = new double[npmax];
  w = new double[npmax];
  #ifdef __JDOTE_TEST__
  ubar = new double[npmax];
  vbar = new double[npmax];
  wbar = new double[npmax];
  #endif

  // charge
  q = new double[npmax];
  // ID
  if (TrackParticleID) {
    partID   = new long long[npmax];
    partRank = new long long[npmax];
  }

  if (test) {
    partEx = new double[npmax];
    partEy = new double[npmax];
    partEz = new double[npmax];
    partBx = new double[npmax];
    partBy = new double[npmax];
    partBz = new double[npmax];
  } else {
    partEx = 0x0;
    partEy = 0x0;
    partEz = 0x0;
    partBx = 0x0;
    partBy = 0x0;
    partBz = 0x0;
  }

  if (ParticlesDownsampleFactor==1) {
    qd = 0x0;
    xd = 0x0;
    yd = 0x0;
    zd = 0x0;
    ud = 0x0;
    vd = 0x0;
    wd = 0x0;
  }
  else {
   qd = new double[npmax];
   xd = new double[npmax];
   yd = new double[npmax];
   zd = new double[npmax];
   ud = new double[npmax];
   vd = new double[npmax];
   wd = new double[npmax];
  }

  b_X_RIGHT = new double[buffer_size];
  b_X_RIGHT_ptr = b_X_RIGHT;    // alias to make the resize
  b_X_LEFT = new double[buffer_size];
  b_X_LEFT_ptr = b_X_LEFT;      // alias to make the resize
  b_Y_RIGHT = new double[buffer_size];
  b_Y_RIGHT_ptr = b_Y_RIGHT;    // alias to make the resize
  b_Y_LEFT = new double[buffer_size];
  b_Y_LEFT_ptr = b_Y_LEFT;      // alias to make the resize
  b_Z_RIGHT = new double[buffer_size];
  b_Z_RIGHT_ptr = b_Z_RIGHT;    // alias to make the resize
  b_Z_LEFT = new double[buffer_size];
  b_Z_LEFT_ptr = b_Z_LEFT;      // alias to make the resize

  SaveHeatFluxTensor = col->getSaveHeatFluxTensor();
  // if RESTART is true initialize the particle in allocate method
  restart = col->getRestart_status();
  if (restart != 0) {
    cout << " Restart not implemented." << endl; 
  }

  K_removed = 0;
  Q_removed = 0;
  //process_mem_usage(vm1, res1);
  //printf("Memory actually allocated: %g %g\n", vm1-vm0, res1-res0);

  ComputeMM = col->getExactMM();

}

unsigned int Particles3Dcomm::solveP3(double *x,double a,double b,double c) {
 
  double a2 = a*a;
  double q  = (a2 - 3*b)/9;
  double r  = (a*(2*a2-9*b) + 27*c)/54;
  double r2 = r*r;
  double q3 = q*q*q;
  double A,B;
  if (r2<q3) {
    double t=r/sqrt(q3);
    if( t<-1) t=-1;
    if( t> 1) t= 1;
    t=acos(t);
    a/=3; q=-2*sqrt(q);
    x[0]=q*cos(t/3)-a;
    x[1]=q*cos((t+(2.0*M_PI))/3)-a;
    x[2]=q*cos((t-(2.0*M_PI))/3)-a;
    return 3;
  }
  else {
    A =-pow(fabs(r)+sqrt(r2-q3),1./3);
    if( r<0 ) A=-A;
    B = (0==A ? 0 : q/A);
    
    a/=3;
    x[0] =(A+B)-a;
    x[1] =-0.5*(A+B)-a;
    x[2] = 0.5*sqrt(3.)*(A-B);
    if(fabs(x[2])<1.e-12) { x[2]=x[1]; return 2; }
    
    return 1;
  }
}

/** Solve quartics */
std::complex<double>* Particles3Dcomm::solve_quartic(double a, double b, double c, double d) {
 
  double a3 = -b;
  double b3 =  a*c -4.*d;
  double c3 = -a*a*d - c*c + 4.*b*d;
  
  // cubic resolvent
  // y^3 − b*y^2 + (ac−4d)*y − a^2*d−c^2+4*b*d = 0
  
  double x3[3];
  unsigned int iZeroes = solveP3(x3, a3, b3, c3);
  
  double q1, q2, p1, p2, D, sqD, y;
  
  y = x3[0];
  // THE ESSENCE - choosing Y with maximal absolute value !
  if(iZeroes != 1)
  {
  	if(fabs(x3[1]) > fabs(y)) y = x3[1];
  	if(fabs(x3[2]) > fabs(y)) y = x3[2];
  }
  
  // h1+h2 = y && h1*h2 = d  <=>  h^2 -y*h + d = 0    (h === q)
  
  D = y*y - 4*d;
  if(fabs(D) < 1.e-12) //in other words - D==0
  {
  	q1 = q2 = y * 0.5;
  	// g1+g2 = a && g1+g2 = b-y   <=>   g^2 - a*g + b-y = 0    (p === g)
  	D = a*a - 4*(b-y);
  	if(fabs(D) < 1.e-12) //in other words - D==0
  		p1 = p2 = a * 0.5;
  
  	else
  	{
  		sqD = sqrt(D);
  		p1 = (a + sqD) * 0.5;
  		p2 = (a - sqD) * 0.5;
  	}
  }
  else
  {
  	sqD = sqrt(D);
  	q1 = (y + sqD) * 0.5;
  	q2 = (y - sqD) * 0.5;
  	// g1+g2 = a && g1*h2 + g2*h1 = c       ( && g === p )  Krammer
  	p1 = (a*q1-c)/(q1-q2);
  	p2 = (c-a*q2)/(q1-q2);
  }

  std::complex<double>* retval = new std::complex<double>[4];

  // solving quadratic eq. - x^2 + p1*x + q1 = 0
  D = p1*p1 - 4*q1;
  if (D < 0.0) {
    retval[0].real( -p1 * 0.5 );
    retval[0].imag( sqrt(-D) * 0.5 );
    retval[1] = std::conj(retval[0]);
  }
  else {
    sqD = sqrt(D);
    retval[0].real( (-p1 + sqD) * 0.5 );
    retval[1].real( (-p1 - sqD) * 0.5 );
  }
  
  // solving quadratic eq. - x^2 + p2*x + q2 = 0
  D = p2*p2 - 4*q2;
  if (D < 0.0) {
    retval[2].real( -p2 * 0.5 );
    retval[2].imag( sqrt(-D) * 0.5 );
    retval[3] = std::conj(retval[2]);
  }
  else {
    sqD = sqrt(D);
    retval[2].real( (-p2 + sqD) * 0.5 );
    retval[3].real( (-p2 - sqD) * 0.5 );
  }
  
  return retval;
}

/** Load particles from the old method of saving them  in a file per processor*/
void Particles3Dcomm::ReadFromMultipleFiles(bool test, int species, long long initnpmax, Collective * col, VirtualTopology3D * vct, Grid * grid) {


  if (vct->getCartesian_rank() == 0 && ns == 0)
    cout << "LOADING PARTICLES FROM RESTART FILE in " + col->getRestartDirName() + "/proc.hdf" << endl;
  stringstream ss;
  ss << vct->getCartesian_rank();
  string name_file = col->getRestartDirName() + "/proc" + ss.str() + ".hdf";
  // hdf stuff
  hid_t file_id, dataspace;
  hid_t datatype, dataset_id;
  herr_t status;
  size_t size;
  hsize_t dims_out[1];        /* dataset dimensions */
  int status_n;

  // open the hdf file
  file_id = H5Fopen(name_file.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
  if (file_id < 0) {
    cout << "couldn't open file: " << name_file << endl;
    cout << "RESTART NOT POSSIBLE" << endl;
  }

  stringstream species_name;
  species_name << ns;
  stringstream cycle_name;
  cycle_name << col->getLast_cycle();
  // the cycle of the last restart is set to 0
  string name_dataset = "/particles/species_" + species_name.str() + "/x/cycle_"+cycle_name.str();
  dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
	if (dataset_id < 0){
		 nop = 0 ;
	}
	else
	{
  datatype = H5Dget_type(dataset_id);
  size = H5Tget_size(datatype);
  dataspace = H5Dget_space(dataset_id); /* dataspace handle */
  status_n = H5Sget_simple_extent_dims(dataspace, dims_out, NULL);

  // get how many particles there are on this processor for this species
  status_n = H5Sget_simple_extent_dims(dataspace, dims_out, NULL);
  nop = dims_out[0];          // this the number of particles on the processor!
  // get x
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, x);
  // close the data set
  status = H5Dclose(dataset_id);

  // get y
  name_dataset = "/particles/species_" + species_name.str() + "/y/cycle_"+cycle_name.str();
  dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, y);
  status = H5Dclose(dataset_id);

  // get z
  name_dataset = "/particles/species_" + species_name.str() + "/z/cycle_"+cycle_name.str();
  dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, z);
  status = H5Dclose(dataset_id);

  // get u
  name_dataset = "/particles/species_" + species_name.str() + "/u/cycle_"+cycle_name.str();
  dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, u);
  status = H5Dclose(dataset_id);
  // get v
  name_dataset = "/particles/species_" + species_name.str() + "/v/cycle_"+cycle_name.str();
  dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v);
  status = H5Dclose(dataset_id);
  // get w
  name_dataset = "/particles/species_" + species_name.str() + "/w/cycle_"+cycle_name.str();
  dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, w);
  status = H5Dclose(dataset_id);
  // get q
  name_dataset = "/particles/species_" + species_name.str() + "/q/cycle_"+cycle_name.str();
  dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, q);
  status = H5Dclose(dataset_id);
  // ID
 /*
  if (TrackParticleID) {
    // herr_t (*old_func)(void*); // HDF 1.6
    H5E_auto2_t old_func;      // HDF 1.8.8
    void *old_client_data;
    H5Eget_auto2(H5E_DEFAULT, &old_func, &old_client_data);  // HDF 1.8.8
    /// Turn off error handling
    // H5Eset_auto(NULL, NULL); // HDF 1.6
    H5Eset_auto2(H5E_DEFAULT, 0, 0); // HDF 1.8
    name_dataset = "/particles/species_" + species_name.str() + "/ID/cycle_0";
    dataset_id = H5Dopen2(file_id, name_dataset.c_str(), H5P_DEFAULT); // HDF 1.8.8

    // H5Eset_auto(old_func, old_client_data); // HDF 1.6
    H5Eset_auto2(H5E_DEFAULT, old_func, old_client_data);
    if (dataset_id > 0)
      status = H5Dread(dataset_id, H5T_NATIVE_ULONG, H5S_ALL, H5S_ALL, H5P_DEFAULT, ParticleID);
    else {
      for (register long long counter = 0; counter < nop; counter++)
        ParticleID[counter] = counter * (unsigned long) pow(10.0, BirthRank[1]) + BirthRank[0];
    }
  }
  */
	}
  // close the hdf file
  status = H5Fclose(file_id);

}

/** calculate the weights given the position of particles 0,0,0 is the left,left, left node */
void Particles3Dcomm::calculateWeights(double weight[][2][2], double xp, double yp, double zp, int ix, int iy, int iz, Grid * grid) {
  double xi[2], eta[2], zeta[2];
  xi[0] = xp - grid->getXN(ix - 1, iy, iz);
  eta[0] = yp - grid->getYN(ix, iy - 1, iz);
  zeta[0] = zp - grid->getZN(ix, iy, iz - 1);
  xi[1] = grid->getXN(ix, iy, iz) - xp;
  eta[1] = grid->getYN(ix, iy, iz) - yp;
  zeta[1] = grid->getZN(ix, iy, iz) - zp;
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
        weight[i][j][k] = xi[i] * eta[j] * zeta[k] * invVOL;
}



/** Compute the mass matrix and the implicit current */
void Particles3Dcomm::computeMoments(Field * EMf, Collective * col, Grid * grid, VirtualTopology3D * vct) {
  const double inv_dx = 1.0 / dx;
  const double inv_dy = 1.0 / dy;
  const double inv_dz = 1.0 / dz;
  double alphaU, alphaV, alphaW;
  double Bxl, Byl, Bzl;
  double Exl, Eyl, Ezl;
  double Fxl=0.0, Fyl=0.0, Fzl=0.0;

  double beta = 0.5*qom*dt;

  // Get E field (only if relativistic)
  double ***Ex, ***Ey, ***Ez, ***Ex_ext, ***Ey_ext, ***Ez_ext;
  if (Relativistic) {
//    Ex = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getExsm(col, vct));
//    Ey = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEysm(col, vct));
//    Ez = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEzsm(col, vct));
    Ex = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getExth());
    Ey = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEyth());
    Ez = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEzth());
    Ex_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEx_ext());
    Ey_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEy_ext());
    Ez_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEz_ext());
  }

  // Get external forces (if present)
  // double ***Fpextx, ***Fpexty, ***Fpextz;
  std::complex<double> **aaF; 
  std::complex<double> ac[3];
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

  if (EMf->getParticleExternalForce()) {
//    Fpextx = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getFpextx(col, vct));
//    Fpexty = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getFpexty(col, vct));
//    Fpextz = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getFpextz(col, vct));
    aaF = asgArr2(std::complex<double>, 6, 3, EMf->getaaF());
  }

  // Get B field
  double ***Bx = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx());
  double ***By = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy());
  double ***Bz = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz());
  double ***Bx_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx_ext());
  double ***By_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy_ext());
  double ***Bz_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz_ext());

  double Fext      = EMf->getFext();

 //#pragma omp parallel
  {
    //#pragma omp for
    for (long long ip = 0; ip < nop; ip++)
    {
      #ifdef __PROFILING__
      clocks->start(6);
      #endif
      const int ix = 2 + int (floor((x[ip] - xstart) * inv_dx));
      const int iy = 2 + int (floor((y[ip] - ystart) * inv_dy));
      const int iz = 2 + int (floor((z[ip] - zstart) * inv_dz));
      double weight[2][2][2];
      double temp[2][2][2];
      calculateWeights( weight, x[ip], y[ip], z[ip], ix, iy, iz, grid);

      // EM fields: Grid -> particle
      Bxl = 0.0;
      Byl = 0.0;
      Bzl = 0.0;
      for (int i=0; i<=1; i++)
        for (int j=0; j<=1; j++)
          for (int k=0; k<=1; k++) {
            Bxl += weight[i][j][k] * (Bx[ix-i][iy-j][iz-k] + Fext*Bx_ext[ix-i][iy-j][iz-k]);
            Byl += weight[i][j][k] * (By[ix-i][iy-j][iz-k] + Fext*By_ext[ix-i][iy-j][iz-k]);
            Bzl += weight[i][j][k] * (Bz[ix-i][iy-j][iz-k] + Fext*Bz_ext[ix-i][iy-j][iz-k]);
//            if (Fext!=Fext || 
//                Bx_ext[ix-i][iy-j][iz-k]!=Bx_ext[ix-i][iy-j][iz-k] ||
//                By_ext[ix-i][iy-j][iz-k]!=By_ext[ix-i][iy-j][iz-k] ||
//                Bz_ext[ix-i][iy-j][iz-k]!=Bz_ext[ix-i][iy-j][iz-k]) 
//              cout << Bx_ext[ix-i][iy-j][iz-k] << " " <<
//                      By_ext[ix-i][iy-j][iz-k] << " " <<
//                      Bz_ext[ix-i][iy-j][iz-k] << endl;
          }

      if (Relativistic) {
        Exl = 0.0;
        Eyl = 0.0;
        Ezl = 0.0;
        for (int i=0; i<=1; i++)
          for (int j=0; j<=1; j++)
            for (int k=0; k<=1; k++) {
              Exl += weight[i][j][k] * (Ex[ix-i][iy-j][iz-k] + Fext*Ex_ext[ix-i][iy-j][iz-k]);
              Eyl += weight[i][j][k] * (Ey[ix-i][iy-j][iz-k] + Fext*Ey_ext[ix-i][iy-j][iz-k]);
              Ezl += weight[i][j][k] * (Ez[ix-i][iy-j][iz-k] + Fext*Ez_ext[ix-i][iy-j][iz-k]);
            }
      }

      if (EMf->getParticleExternalForce()) {
        Fxl = 0.0;
        Fyl = 0.0;
        Fzl = 0.0;
//        for (int i=0; i<=1; i++)
//          for (int j=0; j<=1; j++)
//            for (int k=0; k<=1; k++) {
//              Fxl += weight[i][j][k] * Fpextx[ix-i][iy-j][iz-k];
//              Fyl += weight[i][j][k] * Fpexty[ix-i][iy-j][iz-k];
//              Fzl += weight[i][j][k] * Fpextz[ix-i][iy-j][iz-k];
//            }
        for (int nn=0; nn<3; nn++) ac[nn] = std::complex<double>(0.0, 0.0);
        // Compute complex acc from aaFourier
        for (int nn=0; nn<3; nn++)
          for (int mm=0; mm<6; mm++) {
            double kdotx = kk[mm][0]*x[ip] + kk[mm][1]*y[ip] + kk[mm][2]*z[ip];        
            ac[nn] += aaF[mm][nn]*(std::complex<double>(std::cos(kdotx), std::sin(kdotx)));
          }
        // Store real acceleration
        Fxl = std::real(ac[0]);
        Fyl = std::real(ac[1]);
        Fzl = std::real(ac[2]);
      }

      // Rotation matrix alpha:
      double Gamma = 1.0;
      if (Relativistic) {
        if (RelPusher=="Boris") { 
          // Boris pusher:
          double upx = u[ip] + qom*dt/2.*Exl + dt/2.*Fxl;
          double upy = v[ip] + qom*dt/2.*Eyl + dt/2.*Fyl;
          double upz = w[ip] + qom*dt/2.*Ezl + dt/2.*Fzl;
          Gamma = sqrt(1. + (upx*upx+upy*upy+upz*upz)/c/c);
	}
	else if (RelPusher=="LapentaMarkidis") { 
          // Lapenta-Markidis pusher:
          double gn = sqrt(1. + (u[ip]*u[ip]+v[ip]*v[ip]+w[ip]*w[ip])/c/c);
          //  Really bad way to compute Gamma apparently?
          //  Gamma = gn + dt*qom/2.*(Exl*u[ip]+Eyl*v[ip]+Ezl*w[ip])/gn;

          double epsx = qom*dt*0.5*Exl + dt/2.*Fxl;
          double epsy = qom*dt*0.5*Eyl + dt/2.*Fyl;
          double epsz = qom*dt*0.5*Ezl + dt/2.*Fzl;
          double betax = qom*dt*0.5*Bxl/c;
          double betay = qom*dt*0.5*Byl/c;
          double betaz = qom*dt*0.5*Bzl/c;
          double beta2 = betax*betax+betay*betay+betaz*betaz;
          double upx = u[ip] + epsx;
          double upy = v[ip] + epsy;
          double upz = w[ip] + epsz;
      
          // Polynomial coefficients
          double updote = upx*epsx+upy*epsy+upz*epsz;
          double bdote = betax*epsx+betay*epsy+betaz*epsz;
          double updotb = upx*betax+upy*betay+upz*betaz;
          double upcrossb_x = (upy*betaz-upz*betay);
          double upcrossb_y = (-upx*betaz+upz*betax);
          double upcrossb_z = (upx*betay-upy*betax);
          double aa = updote - beta2;
          double bb = upcrossb_x*epsx+upcrossb_y*epsy+upcrossb_z*epsz+ gn*beta2;
          double cc = updotb*bdote;

//          // New way of solving (doesn't work?)
//          std::complex<double>* solutions = solve_quartic(gn, aa, bb, cc);
//    
//          Gamma = 1.0;
//          for (int ic=0; ic<4; ic++) {
//            if (solutions[ic].imag()==0.0) Gamma = max(Gamma,solutions[ic].real());
//          }
//    
//          delete[] solutions;

          // Old way of computing Gamma
          // Solution coefficients
          double AA = 2.*aa/3.+gn*gn/4.;
          double BB = 4.*aa*gn+8.*bb+gn*gn*gn;
          double DD = aa*aa-3.*bb*gn-12.*cc;
          double FF = -2.*aa*aa*aa+9.*aa*bb*gn-72.*aa*cc+27.*bb*bb-27.*cc*gn*gn;
          std::complex<double> GG = FF*FF-4.*DD*DD*DD;
          std::complex<double> EE;
          if (std::real((FF+sqrt(GG))/2.)<0.) EE = -pow(-(FF+sqrt(GG))/2.,1./3.);
          else EE = pow((FF+sqrt(GG))/2.,1./3.);
          std::complex<double> CC = DD/(EE+1.e-20)/3.+EE/3.;
          // Solution
          std::complex<double> gbarc = gn/4.+sqrt(2.*AA+BB/4./sqrt(AA+CC+1.e-20)-CC)/2.+sqrt(AA+CC)/2.;
          Gamma = (double) std::real(gbarc);
	}
      }
      // GL Jun3, 2023 division by c added
      double omcx = beta * Bxl/Gamma / c;
      double omcy = beta * Byl/Gamma / c;
      double omcz = beta * Bzl/Gamma / c;
      double oxx = omcx*omcx;
      double oyy = omcy*omcy;
      double ozz = omcz*omcz;
      double oxy = omcy*omcx;
      double oxz = omcx*omcz;
      double oyz = omcy*omcz;
      double denom = 1.0 / (1.0 + oxx + oyy + ozz)/Gamma;
    
      double alpha[3][3];
      alpha[0][0] = ( 1.0  + oxx)*denom;
      alpha[0][1] = ( omcz + oxy)*denom;
      alpha[0][2] = (-omcy + oxz)*denom;

      alpha[1][0] = (-omcz + oxy)*denom;
      alpha[1][1] = ( 1.0  + oyy)*denom;
      alpha[1][2] = ( omcx + oyz)*denom;

      alpha[2][0] = ( omcy + oxz)*denom;
      alpha[2][1] = (-omcx + oyz)*denom;
      alpha[2][2] = ( 1.0  + ozz)*denom;

      double qau = q[ip]*(alpha[0][0]*(u[ip]+dt/2.*Fxl) + alpha[0][1]*(v[ip]+dt/2.*Fyl) + alpha[0][2]*(w[ip]+dt/2.*Fzl));
      double qav = q[ip]*(alpha[1][0]*(u[ip]+dt/2.*Fxl) + alpha[1][1]*(v[ip]+dt/2.*Fyl) + alpha[1][2]*(w[ip]+dt/2.*Fzl));
      double qaw = q[ip]*(alpha[2][0]*(u[ip]+dt/2.*Fxl) + alpha[2][1]*(v[ip]+dt/2.*Fyl) + alpha[2][2]*(w[ip]+dt/2.*Fzl));

      //double vbEx = u[ip];
      //double vbEy = v[ip];
      //double vbEz = w[ip];
      //double edotb = vbEx * omcx + vbEy * omcy + vbEz * omcz;
      //qau = q[ip]*(vbEx + (vbEy * omcz - vbEz * omcy + edotb * omcx)) * denom;
      //qav = q[ip]*(vbEy + (vbEz * omcx - vbEx * omcz + edotb * omcy)) * denom;
      //qaw = q[ip]*(vbEz + (vbEx * omcy - vbEy * omcx + edotb * omcz)) * denom;


      #ifdef __PROFILING__
      clocks->stop(6);
      #endif

     #ifdef __PROFILING__
     clocks->start(7);
     #endif

     #ifndef _CHARGE_FROM_CURRENT_
     // add charge density               
     for (int ii = 0; ii < 2; ii++)
       for (int jj = 0; jj < 2; jj++)
         for (int kk = 0; kk < 2; kk++) {
           temp[ii][jj][kk] = q[ip]* weight[ii][jj][kk];
         }
     EMf->addRho(temp, ix, iy, iz, ns);
     #else 
     if (ns == 1) {
       for (int ii = 0; ii < 2; ii++)
         for (int jj = 0; jj < 2; jj++)
           for (int kk = 0; kk < 2; kk++) {
             temp[ii][jj][kk] = q[ip]* weight[ii][jj][kk];
           }
       EMf->addRho(temp, ix, iy, iz, ns);
     }
     #endif

     #ifdef __PROFILING__
     clocks->stop(7);
     #endif

      #ifdef __PROFILING__
      clocks->start(8);
      #endif
      // add implicit current density - X
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = qau* weight[ii][jj][kk];
      EMf->addJxh(temp, ix, iy, iz, ns);

      // add implicit current density - Y
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = qav* weight[ii][jj][kk];
      EMf->addJyh(temp, ix, iy, iz, ns);

      // add implicit current density - Z
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = qaw* weight[ii][jj][kk];
      EMf->addJzh(temp, ix, iy, iz, ns);
      #ifdef __PROFILING__
      clocks->stop(8);
      #endif

      #ifdef __PROFILING__
      clocks->start(9);
      #endif

      if(ComputeMM){
    	 // if (vct->getCartesian_rank() == 0)
    	      //cout << "*** MM CALCULATION ***" << endl;
      // Mass Matrix:
      //  Each node of the cell in which the particle is:
      for (int i=0; i<2; i++) 
        for (int j=0; j<2; j++) 
          for (int k=0; k<2; k++) {
            int ni = ix-i;
            int nj = iy-j;
            int nk = iz-k;

            // Only half of the possible nodes  (M is symmetric)
            for (int c=0; c<14; c++) {
            //for (int c=0; c<27; c++) {
              int n2i = ni + NeNo.getX(c);
              int n2j = nj + NeNo.getY(c);
              int n2k = nk + NeNo.getZ(c);

              int i2 = ix - n2i;
              int j2 = iy - n2j;
              int k2 = iz - n2k;

              // Check if this node is one of the cell in which the particle is:
              if (i2>=0 && i2<2 && j2>=0 && j2<2 && k2>=0 && k2<2) {
                //Mass[i][j][j] 
                double qww = q[ip]*beta*weight[i][j][k]*weight[i2][j2][k2];
                double val[3][3];
                for (int ind1=0; ind1<3; ind1++)
                   for (int ind2=0; ind2<3; ind2++) val[ind1][ind2] = alpha[ind2][ind1]*qww;

                EMf->addMass(val, ni, nj, nk, c);
              }

            }
          }

      }
        #ifdef __PROFILING__
        clocks->stop(9);
        #endif
    }
  }
}

/** Compute the mass matrix for the charge initialization */
void Particles3Dcomm::computeMassMatrices(Field * EMf, Grid * grid, VirtualTopology3D * vct) {
  const double inv_dx = 1.0 / dx;
  const double inv_dy = 1.0 / dy;
  const double inv_dz = 1.0 / dz;

  EMf->setZeroMass();

 //#pragma omp parallel
  {
    //#pragma omp for
    for (long long ip = 0; ip < nop; ip++)
    {
      const int ix = 2 + int (floor((x[ip] - xstart) * inv_dx));
      const int iy = 2 + int (floor((y[ip] - ystart) * inv_dy));
      const int iz = 2 + int (floor((z[ip] - zstart) * inv_dz));
      double weight[2][2][2];
      calculateWeights( weight, x[ip], y[ip], z[ip], ix, iy, iz, grid);

      //  Each node of the cell in which the particle is:
      for (int i=0; i<2; i++) 
        for (int j=0; j<2; j++) 
          for (int k=0; k<2; k++) {
            int ni = ix-i;
            int nj = iy-j;
            int nk = iz-k;

            // Only half of the possible nodes  (M is symetric)
            for (int c=0; c<14; c++) {
            //for (int c=0; c<27; c++) {
              int n2i = ni + NeNo.getX(c);
              int n2j = nj + NeNo.getY(c);
              int n2k = nk + NeNo.getZ(c);

              int i2 = ix - n2i;
              int j2 = iy - n2j;
              int k2 = iz - n2k;

              // Check if this node is one of the cell in which the particle is:
              if (i2>=0 && i2<2 && j2>=0 && j2<2 && k2>=0 && k2<2) {
                //Mass[i][j][j] 
                double ww = weight[i][j][k]*weight[i2][j2][k2];
                EMf->addMassXX(ww, ni, nj, nk, c);
              }

            }
          }
    }
  }
}
/** Compute only the charge density **/
void Particles3Dcomm::computeCharge(Field * EMf, Grid * grid, VirtualTopology3D * vct) {

  const double inv_dx = 1.0 / dx;
  const double inv_dy = 1.0 / dy;
  const double inv_dz = 1.0 / dz;
 //#pragma omp parallel
  {
    //#pragma omp for
    for (long long ip = 0; ip < nop; ip++)
    {
      const int ix = 2 + int (floor((x[ip] - xstart) * inv_dx));
      const int iy = 2 + int (floor((y[ip] - ystart) * inv_dy));
      const int iz = 2 + int (floor((z[ip] - zstart) * inv_dz));
      double weight[2][2][2];
      double temp[2][2][2];
      calculateWeights( weight, x[ip], y[ip], z[ip], ix, iy, iz, grid);

      // add charge density               
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++) {
            temp[ii][jj][kk] = q[ip]*weight[ii][jj][kk];
          }
      EMf->addRho(temp, ix, iy, iz, ns);

      // add number of particles          
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++) {
          }
      EMf->addN(weight, ix, iy, iz, ns);
    }
  }
}


/** Compute the currents (for writting the results) */
void Particles3Dcomm::computeCurrent(Field * EMf, Grid * grid, VirtualTopology3D * vct) {

  const double inv_dx = 1.0 / dx;
  const double inv_dy = 1.0 / dy;
  const double inv_dz = 1.0 / dz;
 //#pragma omp parallel
  {
    //#pragma omp for
    for (long long ip = 0; ip < nop; ip++)
    {
      const int ix = 2 + int (floor((x[ip] - xstart) * inv_dx));
      const int iy = 2 + int (floor((y[ip] - ystart) * inv_dy));
      const int iz = 2 + int (floor((z[ip] - zstart) * inv_dz));
      double weight[2][2][2];
      double temp[2][2][2];
      calculateWeights( weight, x[ip], y[ip], z[ip], ix, iy, iz, grid);

      double gn = 1.0;
      double gn_Ef = 1.0; // is used when computing energy 
      if (Relativistic) {
        gn = sqrt(1. + (u[ip]*u[ip]+v[ip]*v[ip]+w[ip]*w[ip])/c/c);
        gn_Ef = gn;
      }
      else gn_Ef = 0.5 * (u[ip]*u[ip]+v[ip]*v[ip]+w[ip]*w[ip])/c/c; // TODO: there might be a problem in units if c is not 1

      // add current density - X
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip]*u[ip]/gn*weight[ii][jj][kk];
      EMf->addJx(temp, ix, iy, iz, ns);

      // add current density - Y
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip]*v[ip]/gn*weight[ii][jj][kk];
      EMf->addJy(temp, ix, iy, iz, ns);

      // add current density - Z
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip]*w[ip]/gn*weight[ii][jj][kk];
      EMf->addJz(temp, ix, iy, iz, ns);

      // Pxx - add pressure tensor
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip] * u[ip]*u[ip]/gn * weight[ii][jj][kk];
      EMf->addPxx(temp, ix, iy, iz, ns);
      // Pxy - add pressure tensor
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip] * u[ip]*v[ip]/gn * weight[ii][jj][kk];
      EMf->addPxy(temp, ix, iy, iz, ns);
      // Pxz - add pressure tensor
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip] * u[ip]*w[ip]/gn * weight[ii][jj][kk];
      EMf->addPxz(temp, ix, iy, iz, ns);
      // Pyy - add pressure tensor
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip] * v[ip]*v[ip]/gn * weight[ii][jj][kk];
      EMf->addPyy(temp, ix, iy, iz, ns);
      // Pyz - add pressure tensor
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip] * v[ip]*w[ip]/gn * weight[ii][jj][kk];
      EMf->addPyz(temp, ix, iy, iz, ns);
      // Pzz - add pressure tensor
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip] * w[ip]*w[ip]/gn * weight[ii][jj][kk];
      EMf->addPzz(temp, ix, iy, iz, ns);

     
      // add energy flux density - X
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = u[ip] * (q[ip]/qom) * gn_Ef * weight[ii][jj][kk];
      EMf->addEFx(temp, ix, iy, iz, ns);
      // add energy flux density - Y
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = v[ip] * (q[ip]/qom) * gn_Ef * weight[ii][jj][kk];
      EMf->addEFy(temp, ix, iy, iz, ns);
      // add energy flux density - Z
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = w[ip] * (q[ip]/qom) * gn_Ef * weight[ii][jj][kk];
      EMf->addEFz(temp, ix, iy, iz, ns);
      if (SaveHeatFluxTensor) {
        // add Q_xxx = int f vx*vx*vx dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(u[ip]*u[ip]*u[ip]) * weight[ii][jj][kk];   // TODO: fix this for relativistic case
        EMf->addQxxx(temp, ix, iy, iz, ns);
        // add Q_xxy = int f vx*vx*vy dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(u[ip]*u[ip]*v[ip]) * weight[ii][jj][kk];
        EMf->addQxxy(temp, ix, iy, iz, ns);
        // add Q_xyy = int f vx*vy*vy dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(u[ip]*v[ip]*v[ip]) * weight[ii][jj][kk];
        EMf->addQxyy(temp, ix, iy, iz, ns);
        // add Q_xzz = int f vx*vz*vz dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(u[ip]*w[ip]*w[ip]) * weight[ii][jj][kk];
        EMf->addQxzz(temp, ix, iy, iz, ns);
        // add Q_yyy = int f vy*vy*vy dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(v[ip]*v[ip]*v[ip]) * weight[ii][jj][kk];
        EMf->addQyyy(temp, ix, iy, iz, ns);
        // add Q_yzz = int f vy*vz*vz dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(v[ip]*w[ip]*w[ip]) * weight[ii][jj][kk];
        EMf->addQyzz(temp, ix, iy, iz, ns);
        // add Q_zzz = int f vz*vz*vz dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(w[ip]*w[ip]*w[ip]) * weight[ii][jj][kk];
        EMf->addQzzz(temp, ix, iy, iz, ns);
        // add Q_xyz = int f vx*vy*vz dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(u[ip]*v[ip]*w[ip]) * weight[ii][jj][kk];
        EMf->addQxyz(temp, ix, iy, iz, ns);
        // add Q_xxz = int f vx*vx*vz dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(u[ip]*u[ip]*w[ip]) * weight[ii][jj][kk];
        EMf->addQxxz(temp, ix, iy, iz, ns);
        // add Q_yyz = int f vy*vy*vz dvx dvy dvz
        for (int ii = 0; ii < 2; ii++)
          for (int jj = 0; jj < 2; jj++)
            for (int kk = 0; kk < 2; kk++)
              temp[ii][jj][kk] = (q[ip]/qom) *(v[ip]*v[ip]*w[ip]) * weight[ii][jj][kk];
        EMf->addQyyz(temp, ix, iy, iz, ns);
      }
    }
  }
}
/** Compute the currents (for writing the results) */
void Particles3Dcomm::computeCurrentBar(Field * EMf, Grid * grid, VirtualTopology3D * vct) {

  const double inv_dx = 1.0 / dx;
  const double inv_dy = 1.0 / dy;
  const double inv_dz = 1.0 / dz;
 //#pragma omp parallel
  {
    //#pragma omp for
    for (long long ip = 0; ip < nop; ip++)
    {
      const int ix = 2 + int (floor((x[ip] - xstart) * inv_dx));
      const int iy = 2 + int (floor((y[ip] - ystart) * inv_dy));
      const int iz = 2 + int (floor((z[ip] - zstart) * inv_dz));
      double weight[2][2][2];
      double temp[2][2][2];
      calculateWeights( weight, x[ip], y[ip], z[ip], ix, iy, iz, grid);

      // add charge density               
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++) {
            temp[ii][jj][kk] = q[ip]*weight[ii][jj][kk];
          }
      EMf->addRho(temp, ix, iy, iz, ns);

      // add current density - X
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip]*ubar[ip]*weight[ii][jj][kk];
      EMf->addJx(temp, ix, iy, iz, ns);

      // add current density - Y
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip]*vbar[ip]*weight[ii][jj][kk];
      EMf->addJy(temp, ix, iy, iz, ns);

      // add current density - Z
      for (int ii = 0; ii < 2; ii++)
        for (int jj = 0; jj < 2; jj++)
          for (int kk = 0; kk < 2; kk++)
            temp[ii][jj][kk] = q[ip]*wbar[ip]*weight[ii][jj][kk];
      EMf->addJz(temp, ix, iy, iz, ns);

    }
  }
}


/** communicate buffers */
int Particles3Dcomm::communicate(VirtualTopology3D * ptVCT) {
  // allocate buffers
  MPI_Status status;
  int new_buffer_size;
  int npExitingMax;
  // variable for memory availability of space for new particles
  int avail, availALL, avail1, avail2, avail3, avail4, avail5, avail6;
  for (int i = 0; i < buffer_size; i++) {
    b_X_RIGHT[i] = MIN_VAL;
    b_X_LEFT[i] = MIN_VAL;
    b_Y_RIGHT[i] = MIN_VAL;
    b_Y_LEFT[i] = MIN_VAL;
    b_Z_RIGHT[i] = MIN_VAL;
    b_Z_LEFT[i] = MIN_VAL;
  }
  npExitXright = 0, npExitXleft = 0, npExitYright = 0, npExitYleft = 0, npExitZright = 0, npExitZleft = 0, npExit = 0, rightDomain = 0;
  long long np_current = 0, nplast = nop - 1;

  while (np_current < nplast+1){

    // BC on particles
    if (x[np_current] < 0 && ptVCT->getXleft_neighbor_P() == MPI_PROC_NULL)
      BCpart(&x[np_current],&u[np_current],&v[np_current],&w[np_current],Lx,uth,vth,wth,bcPfaceXright,bcPfaceXleft);
    else if (x[np_current] > Lx && ptVCT->getXright_neighbor_P() == MPI_PROC_NULL)
      BCpart(&x[np_current],&u[np_current],&v[np_current],&w[np_current],Lx,uth,vth,wth,bcPfaceXright,bcPfaceXleft); 
    if (y[np_current] < 0 && ptVCT->getYleft_neighbor_P() == MPI_PROC_NULL)  // check it here
      BCpart(&y[np_current],&v[np_current],&u[np_current],&w[np_current],Ly,vth,uth,wth,bcPfaceYright,bcPfaceYleft);
    else if (y[np_current] > Ly && ptVCT->getYright_neighbor_P() == MPI_PROC_NULL) //check it here
      BCpart(&y[np_current],&v[np_current],&u[np_current],&w[np_current],Ly,vth,uth,wth,bcPfaceYright,bcPfaceYleft); 
    if (z[np_current] < 0 && ptVCT->getZleft_neighbor_P() == MPI_PROC_NULL)  // check it here
      BCpart(&z[np_current],&w[np_current],&u[np_current],&v[np_current],Lz,wth,uth,vth,bcPfaceZright,bcPfaceZleft);
    else if (z[np_current] > Lz && ptVCT->getZright_neighbor_P() == MPI_PROC_NULL) //check it here
      BCpart(&z[np_current],&w[np_current],&u[np_current],&v[np_current],Lz,wth,uth,vth,bcPfaceZright,bcPfaceZleft);

    // if the particle exits, apply the boundary conditions add the particle to communication buffer
    if (x[np_current] < xstart || x[np_current] >xend){
      // communicate if they don't belong to the domain
      if (x[np_current] < xstart && ptVCT->getXleft_neighbor_P() != MPI_PROC_NULL){
        // check if there is enough space in the buffer before putting in the particle
        while(((npExitXleft+1)*nVar)>=buffer_size){
          resize_buffers((int) (buffer_size*2)); 
        }
        // put it in the communication buffer
        bufferXleft(b_X_LEFT,np_current,ptVCT);
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);
        npExitXleft++;
      } 
      else if (x[np_current] < xstart && ptVCT->getXleft_neighbor_P() == MPI_PROC_NULL){
        del_pack(np_current,&nplast);
        npExitXleft++;
      } 
      else if (x[np_current] > xend && ptVCT->getXright_neighbor_P() != MPI_PROC_NULL){
        // check if there is enough space in the buffer before putting in the particle
        while(((npExitXright+1)*nVar)>=buffer_size){
          resize_buffers((int) (buffer_size*2)); 
        }
        // put it in the communication buffer
        bufferXright(b_X_RIGHT,np_current,ptVCT);
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);
        npExitXright++;
      }
      else if (x[np_current] > xend && ptVCT->getXright_neighbor_P() == MPI_PROC_NULL){
        del_pack(np_current,&nplast);
        npExitXright++;
      }

    } else  if (y[np_current] < ystart || y[np_current] >yend){
      // communicate if they don't belong to the domain
      if (y[np_current] < ystart && ptVCT->getYleft_neighbor_P() != MPI_PROC_NULL){
        // check if there is enough space in the buffer before putting in the particle
        while(((npExitYleft+1)*nVar)>=buffer_size){
          resize_buffers((int) (buffer_size*2)); 
        }
        // put it in the communication buffer
        bufferYleft(b_Y_LEFT,np_current,ptVCT);
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);
        npExitYleft++;
      }
      else if (y[np_current] < ystart && ptVCT->getYleft_neighbor_P() == MPI_PROC_NULL){
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);
        npExitYleft++;
      }
      else if (y[np_current] > yend && ptVCT->getYright_neighbor_P() != MPI_PROC_NULL){
        // check if there is enough space in the buffer before putting in the particle
        while(((npExitYright+1)*nVar)>=buffer_size){
          resize_buffers((int) (buffer_size*2)); 
        }
        // put it in the communication buffer
        bufferYright(b_Y_RIGHT,np_current,ptVCT);
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);
        npExitYright++;
      }
      else if (y[np_current] > yend && ptVCT->getYright_neighbor_P() == MPI_PROC_NULL){
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);
        npExitYright++;
      }
    } else  if (z[np_current] < zstart || z[np_current] >zend){
      // communicate if they don't belong to the domain
      if (z[np_current] < zstart && ptVCT->getZleft_neighbor_P() != MPI_PROC_NULL){
        // check if there is enough space in the buffer before putting in the particle
        while(((npExitZleft+1)*nVar)>=buffer_size){
          resize_buffers((int) (buffer_size*2)); 
        }
        // put it in the communication buffer
        bufferZleft(b_Z_LEFT,np_current,ptVCT);
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);

        npExitZleft++;
      } 
      else if (z[np_current] < zstart && ptVCT->getZleft_neighbor_P() == MPI_PROC_NULL){
        del_pack(np_current,&nplast);
        npExitZleft++;
      }
      else if (z[np_current] > zend && ptVCT->getZright_neighbor_P() != MPI_PROC_NULL){
        // check if there is enough space in the buffer before putting in the particle
        while(((npExitZright+1)*nVar)>=buffer_size){
          resize_buffers((int) (buffer_size*2)); 
        }
        // put it in the communication buffer
        bufferZright(b_Z_RIGHT,np_current,ptVCT);
        // delete the particle and pack the particle array, the value of nplast changes
        del_pack(np_current,&nplast);

        npExitZright++;
      }
      else if (z[np_current] > zend && ptVCT->getZright_neighbor_P() == MPI_PROC_NULL){
        del_pack(np_current,&nplast);
        npExitZright++;
      }
    }  else {
      // particle is still in the domain, procede with the next particle
      np_current++;
    }

  }

  nop = nplast + 1;
  npExitingMax = 0;
  // calculate the maximum number of particles exiting from this domain
  // use this value to check if communication is needed
  // and to resize the buffer
  npExitingMax = maxNpExiting();
  // broadcast the maximum number of particles exiting for sizing the buffer and to check if communication is really needed
  npExitingMax = reduceMaxNpExiting(npExitingMax);

  /*****************************************************/
  /* SEND AND RECEIVE MESSAGES */
  /*****************************************************/

  new_buffer_size = npExitingMax * nVar + 1;

  if (new_buffer_size > buffer_size) {
    cout << "resizing the receiving buffer" << endl;
    resize_buffers(new_buffer_size);
  }

  if (npExitingMax > 0) {
    communicateParticles(new_buffer_size, b_X_LEFT, b_X_RIGHT, b_Y_LEFT, b_Y_RIGHT, b_Z_LEFT, b_Z_RIGHT, ptVCT);

    // UNBUFFERING
    // message from XLEFT
    avail1 = unbuffer(b_X_RIGHT);
    avail2 = unbuffer(b_X_LEFT);
    avail3 = unbuffer(b_Y_RIGHT);
    avail4 = unbuffer(b_Y_LEFT);
    avail5 = unbuffer(b_Z_RIGHT);
    avail6 = unbuffer(b_Z_LEFT);
    // if one of these numbers is negative than there is not enough space for particles
    avail = avail1 + avail2 + avail3 + avail4 + avail5 + avail6;
    availALL = reduceNumberParticles(avail);
    if (availALL < 0)
      return (-1);              // too many particles coming, save data nad stop simulation
  }

  return (0);                   // everything was fine


}
/** resize the buffers */
void Particles3Dcomm::resize_buffers(int new_buffer_size) {
  cout << "RESIZING FROM " << buffer_size << " TO " << new_buffer_size << endl;
  // resize b_X_LEFT
  double *temp = new double[buffer_size];

  for (int i = 0; i < buffer_size; i++)
    temp[i] = b_X_LEFT_ptr[i];
  // delete[] b_X_LEFT_ptr;
  delete[]b_X_LEFT;
  b_X_LEFT = new double[new_buffer_size];
  for (int i = 0; i < buffer_size; i++)
    b_X_LEFT[i] = temp[i];
  for (int i = buffer_size; i < new_buffer_size; i++)
    b_X_LEFT[i] = MIN_VAL;

  // resize b_X_RIGHT 
  for (int i = 0; i < buffer_size; i++)
    temp[i] = b_X_RIGHT_ptr[i];
  // delete[] b_X_RIGHT_ptr;
  delete[]b_X_RIGHT;
  b_X_RIGHT = new double[new_buffer_size];
  for (int i = 0; i < buffer_size; i++)
    b_X_RIGHT[i] = temp[i];
  for (int i = buffer_size; i < new_buffer_size; i++)
    b_X_RIGHT[i] = MIN_VAL;

  // resize b_Y_RIGHT
  for (int i = 0; i < buffer_size; i++)
    temp[i] = b_Y_RIGHT_ptr[i];
  // delete[] b_Y_RIGHT_ptr;
  delete[]b_Y_RIGHT;
  b_Y_RIGHT = new double[new_buffer_size];
  for (int i = 0; i < buffer_size; i++)
    b_Y_RIGHT[i] = temp[i];
  for (int i = buffer_size; i < new_buffer_size; i++)
    b_Y_RIGHT[i] = MIN_VAL;

  // resize b_Y_LEFT
  for (int i = 0; i < buffer_size; i++)
    temp[i] = b_Y_LEFT_ptr[i];
  // delete[] b_Y_LEFT_ptr;
  delete[]b_Y_LEFT;
  b_Y_LEFT = new double[new_buffer_size];
  for (int i = 0; i < buffer_size; i++)
    b_Y_LEFT[i] = temp[i];
  for (int i = buffer_size; i < new_buffer_size; i++)
    b_Y_LEFT[i] = MIN_VAL;

  // resize b_Z_RIGHT
  for (int i = 0; i < buffer_size; i++)
    temp[i] = b_Z_RIGHT_ptr[i];
  // delete[] b_Z_RIGHT_ptr;
  delete[]b_Z_RIGHT;
  b_Z_RIGHT = new double[new_buffer_size];
  for (int i = 0; i < buffer_size; i++)
    b_Z_RIGHT[i] = temp[i];
  for (int i = buffer_size; i < new_buffer_size; i++)
    b_Z_RIGHT[i] = MIN_VAL;

  // resize b_Z_LEFT
  for (int i = 0; i < buffer_size; i++)
    temp[i] = b_Z_LEFT_ptr[i];
  // delete[] b_Z_LEFT_ptr;
  delete[]b_Z_LEFT;
  b_Z_LEFT = new double[new_buffer_size];
  for (int i = 0; i < buffer_size; i++)
    b_Z_LEFT[i] = temp[i];
  for (int i = buffer_size; i < new_buffer_size; i++)
    b_Z_LEFT[i] = MIN_VAL;

  delete[]temp;

  b_X_RIGHT_ptr = b_X_RIGHT;
  b_Y_RIGHT_ptr = b_Y_RIGHT;
  b_Z_RIGHT_ptr = b_Z_RIGHT;
  b_Y_LEFT_ptr = b_Y_LEFT;
  b_X_LEFT_ptr = b_X_LEFT;
  b_Z_LEFT_ptr = b_Z_LEFT;

  buffer_size = new_buffer_size;
}
/** put a particle exiting to X-LEFT in the bufferXLEFT for communication and check if you're sending the particle to the right subdomain*/
void Particles3Dcomm::bufferXleft(double *b_, long long np_current, VirtualTopology3D * vct) {
  if (x[np_current] < 0)
    b_[npExitXleft * nVar] = x[np_current] + Lx;  // this applies to the the leftmost processor
  else
    b_[npExitXleft * nVar] = x[np_current];
  b_[npExitXleft * nVar + 1] = y[np_current];
  b_[npExitXleft * nVar + 2] = z[np_current];
  b_[npExitXleft * nVar + 3] = u[np_current];
  b_[npExitXleft * nVar + 4] = v[np_current];
  b_[npExitXleft * nVar + 5] = w[np_current];
  b_[npExitXleft * nVar + 6] = q[np_current];
  if (TrackParticleID) {
    b_[npExitXleft * nVar + 7] = partID[np_current];
    b_[npExitXleft * nVar + 8] = partRank[np_current];
  }
  if (testpart) {
    b_[npExitXleft * nVar + 9] = partEx[np_current];
    b_[npExitXleft * nVar +10] = partEy[np_current];
    b_[npExitXleft * nVar +11] = partEz[np_current];
    b_[npExitXleft * nVar +12] = partBx[np_current];
    b_[npExitXleft * nVar +13] = partBy[np_current];
    b_[npExitXleft * nVar +14] = partBz[np_current];

  }

}
/** put a particle exiting to X-RIGHT in the bufferXRIGHT for communication and check if you're sending the particle to the right subdomain*/
void Particles3Dcomm::bufferXright(double *b_, long long np_current, VirtualTopology3D * vct) {
  if (x[np_current] > Lx)
    b_[npExitXright * nVar] = x[np_current] - Lx; // this applies to the right most processor
  else
    b_[npExitXright * nVar] = x[np_current];
  b_[npExitXright * nVar + 1] = y[np_current];
  b_[npExitXright * nVar + 2] = z[np_current];
  b_[npExitXright * nVar + 3] = u[np_current];
  b_[npExitXright * nVar + 4] = v[np_current];
  b_[npExitXright * nVar + 5] = w[np_current];
  b_[npExitXright * nVar + 6] = q[np_current];
  if (TrackParticleID) {
    b_[npExitXright * nVar + 7] = partID[np_current];
    b_[npExitXright * nVar + 8] = partRank[np_current];
  }
  if (testpart) {
    b_[npExitXright * nVar + 9] = partEx[np_current];
    b_[npExitXright * nVar +10] = partEy[np_current];
    b_[npExitXright * nVar +11] = partEz[np_current];
    b_[npExitXright * nVar +12] = partBx[np_current];
    b_[npExitXright * nVar +13] = partBy[np_current];
    b_[npExitXright * nVar +14] = partBz[np_current];

  }
}
/** put a particle exiting to Y-LEFT in the bufferYLEFT for communication and check if you're sending the particle to the right subdomain*/
inline void Particles3Dcomm::bufferYleft(double *b_, long long np_current, VirtualTopology3D * vct) {
  b_[npExitYleft * nVar] = x[np_current];
  if (y[np_current] < 0)
    b_[npExitYleft * nVar + 1] = y[np_current] + Ly;
  else
    b_[npExitYleft * nVar + 1] = y[np_current];
  b_[npExitYleft * nVar + 2] = z[np_current];
  b_[npExitYleft * nVar + 3] = u[np_current];
  b_[npExitYleft * nVar + 4] = v[np_current];
  b_[npExitYleft * nVar + 5] = w[np_current];
  b_[npExitYleft * nVar + 6] = q[np_current];
  if (TrackParticleID) {
    b_[npExitYleft * nVar + 7] = partID[np_current];
    b_[npExitYleft * nVar + 8] = partRank[np_current];
  }
  if (testpart) {
    b_[npExitYleft * nVar + 9] = partEx[np_current];
    b_[npExitYleft * nVar +10] = partEy[np_current];
    b_[npExitYleft * nVar +11] = partEz[np_current];
    b_[npExitYleft * nVar +12] = partBx[np_current];
    b_[npExitYleft * nVar +13] = partBy[np_current];
    b_[npExitYleft * nVar +14] = partBz[np_current];

  }
}
/** put a particle exiting to Y-RIGHT in the bufferYRIGHT for communication and check if you're sending the particle to the right subdomain*/
inline void Particles3Dcomm::bufferYright(double *b_, long long np_current, VirtualTopology3D * vct) {
  b_[npExitYright * nVar] = x[np_current];
  if (y[np_current] > Ly)
    b_[npExitYright * nVar + 1] = y[np_current] - Ly;
  else
    b_[npExitYright * nVar + 1] = y[np_current];
  b_[npExitYright * nVar + 2] = z[np_current];
  b_[npExitYright * nVar + 3] = u[np_current];
  b_[npExitYright * nVar + 4] = v[np_current];
  b_[npExitYright * nVar + 5] = w[np_current];
  b_[npExitYright * nVar + 6] = q[np_current];
  if (TrackParticleID) {
    b_[npExitYright * nVar + 7] = partID[np_current];
    b_[npExitYright * nVar + 8] = partRank[np_current];
  }
  if (testpart) {
    b_[npExitYright * nVar + 9] = partEx[np_current];
    b_[npExitYright * nVar +10] = partEy[np_current];
    b_[npExitYright * nVar +11] = partEz[np_current];
    b_[npExitYright * nVar +12] = partBx[np_current];
    b_[npExitYright * nVar +13] = partBy[np_current];
    b_[npExitYright * nVar +14] = partBz[np_current];

  }
}
/** put a particle exiting to Z-LEFT in the bufferZLEFT for communication and check if you're sending the particle to the right subdomain*/
inline void Particles3Dcomm::bufferZleft(double *b_, long long np_current, VirtualTopology3D * vct) {
  b_[npExitZleft * nVar] = x[np_current];
  b_[npExitZleft * nVar + 1] = y[np_current];
  if (z[np_current] < 0)
    b_[npExitZleft * nVar + 2] = z[np_current] + Lz;
  else
    b_[npExitZleft * nVar + 2] = z[np_current];
  b_[npExitZleft * nVar + 3] = u[np_current];
  b_[npExitZleft * nVar + 4] = v[np_current];
  b_[npExitZleft * nVar + 5] = w[np_current];
  b_[npExitZleft * nVar + 6] = q[np_current];
  if (TrackParticleID) {
    b_[npExitZleft * nVar + 7] = partID[np_current];
    b_[npExitZleft * nVar + 8] = partRank[np_current];
  }
  if (testpart) {
    b_[npExitZleft * nVar + 9] = partEx[np_current];
    b_[npExitZleft * nVar +10] = partEy[np_current];
    b_[npExitZleft * nVar +11] = partEz[np_current];
    b_[npExitZleft * nVar +12] = partBx[np_current];
    b_[npExitZleft * nVar +13] = partBy[np_current];
    b_[npExitZleft * nVar +14] = partBz[np_current];

  }
}
/** put a particle exiting to Z-RIGHT in the bufferZRIGHT for communication and check if you're sending the particle to the right subdomain*/
inline void Particles3Dcomm::bufferZright(double *b_, long long np_current, VirtualTopology3D * vct) {
  b_[npExitZright * nVar] = x[np_current];
  b_[npExitZright * nVar + 1] = y[np_current];
  if (z[np_current] > Lz)
    b_[npExitZright * nVar + 2] = z[np_current] - Lz;
  else
    b_[npExitZright * nVar + 2] = z[np_current];
  b_[npExitZright * nVar + 3] = u[np_current];
  b_[npExitZright * nVar + 4] = v[np_current];
  b_[npExitZright * nVar + 5] = w[np_current];
  b_[npExitZright * nVar + 6] = q[np_current];
  if (TrackParticleID) {
    b_[npExitZright * nVar + 7] = partID[np_current];
    b_[npExitZright * nVar + 8] = partRank[np_current];
  }
  if (testpart) {
    b_[npExitZright * nVar + 9] = partEx[np_current];
    b_[npExitZright * nVar +10] = partEy[np_current];
    b_[npExitZright * nVar +11] = partEz[np_current];
    b_[npExitZright * nVar +12] = partBx[np_current];
    b_[npExitZright * nVar +13] = partBy[np_current];
    b_[npExitZright * nVar +14] = partBz[np_current];

  }
}
/** This unbuffer the last communication */
int Particles3Dcomm::unbuffer(double *b_) {
  long long np_current = 0;
  // put the new particles at the end of the array, and update the number of particles
  while (b_[np_current * nVar] != MIN_VAL) {
    x[nop] = b_[nVar * np_current];
    y[nop] = b_[nVar * np_current + 1];
    z[nop] = b_[nVar * np_current + 2];
    u[nop] = b_[nVar * np_current + 3];
    v[nop] = b_[nVar * np_current + 4];
    w[nop] = b_[nVar * np_current + 5];
    q[nop] = b_[nVar * np_current + 6];
    if (TrackParticleID) {
      partID[nop]   = (long) b_[nVar * np_current + 7];
      partRank[nop] = (long) b_[nVar * np_current + 8];
    }
    if (testpart) {
      partEx[nop] = b_[nVar * np_current + 9]; 
      partEy[nop] = b_[nVar * np_current +10]; 
      partEz[nop] = b_[nVar * np_current +11]; 
      partBx[nop] = b_[nVar * np_current +12]; 
      partBy[nop] = b_[nVar * np_current +13]; 
      partBz[nop] = b_[nVar * np_current +14]; 
    }

    np_current++;
    // these particles need further communication
    if (x[nop] < xstart || x[nop] > xend || y[nop] < ystart || y[nop] > yend || z[nop] < zstart || z[nop] > zend)
      rightDomain++;            // the particle is not in the domain
    nop++;
    if (nop > npmax) {
      cout << "Number of particles in the domain " << nop << " and maxpart = " << npmax << endl;
      MPI_Abort(MPI_COMM_WORLD, -1);
      return (-1);              // end the simulation because you dont have enough space on the array
    }
  }
  return (0);                   // everything was fine
}
/** Delete the a particle from the array and pack the the array, update the number of 
 * particles that are exiting
 * For deleting the particle from the array take the last particle and put it
 * in the position of the particle you want to delete
 * @param np = the index of the particle that must be deleted
 * @param nplast = the index of the last particle in the array
 */
void Particles3Dcomm::del_pack(long long np_current, long long *nplast) {
  x[np_current] = x[*nplast];
  y[np_current] = y[*nplast];
  z[np_current] = z[*nplast];
  u[np_current] = u[*nplast];
  v[np_current] = v[*nplast];
  w[np_current] = w[*nplast];
  q[np_current] = q[*nplast];
  if (TrackParticleID) {
    partID[np_current]   = partID[*nplast];
    partRank[np_current] = partRank[*nplast];
  }
  if (testpart) {
    partEx[np_current] =  partEx[*nplast];
    partEy[np_current] =  partEy[*nplast];
    partEz[np_current] =  partEz[*nplast];
    partBx[np_current] =  partBx[*nplast];
    partBy[np_current] =  partBy[*nplast];
    partBz[np_current] =  partBz[*nplast];

  }
  npExit++;
  (*nplast)--;
}
/** method to calculate how many particles are out of right domain */
int Particles3Dcomm::isMessagingDone(VirtualTopology3D * ptVCT) {
  int result = 0;
  result = reduceNumberParticles(rightDomain);
  if (result > 0 && cVERBOSE && ptVCT->getCartesian_rank() == 0)
    cout << "Further Comunication: " << result << " particles not in the right domain" << endl;
  return (result);

}
/** calculate the maximum number exiting from this domain */
int Particles3Dcomm::maxNpExiting() {
  int maxNp = 0;
  if (npExitXright > maxNp)
    maxNp = npExitXright;
  if (npExitXleft > maxNp)
    maxNp = npExitXleft;
  if (npExitYright > maxNp)
    maxNp = npExitYright;
  if (npExitYleft > maxNp)
    maxNp = npExitYleft;
  if (npExitZright > maxNp)
    maxNp = npExitZright;
  if (npExitZleft > maxNp)
    maxNp = npExitZleft;
  return (maxNp);
}
/** return X-coordinate of particle array */
double *Particles3Dcomm::getXall()  const {
  return (x);
}
/** return X-coordinate of downsampled particles */
double *Particles3Dcomm::getXd(long long npd)  const {

  long long counter = 0;
  for (long long ip=0; ip<nop; ip+=ParticlesDownsampleFactor) {
	  xd[counter] = x[ip];
	  counter++;
  }
  return (xd);
}
/** return Y-coordinate  of particle array */
double *Particles3Dcomm::getYall()  const {
  return (y);
}
/** return Y-coordinate of downsampled particles */
double *Particles3Dcomm::getYd(long long npd)  const {

  long long counter = 0;
  for (long long ip=0; ip<nop; ip+=ParticlesDownsampleFactor) {
	  yd[counter] = y[ip];
	  counter++;
  }
  return (yd);
}
/** return Z-coordinate  of particle array*/
double *Particles3Dcomm::getZall()  const {
  return (z);
}
/** return Z-coordinate of downsampled particles */
double *Particles3Dcomm::getZd(long long npd)  const {

  long long counter = 0;
  for (long long ip=0; ip<nop; ip+=ParticlesDownsampleFactor) {
	  zd[counter] = z[ip];
	  counter++;
  }
  return (zd);
}
/** get X-velocity of particle with label indexPart */
double *Particles3Dcomm::getUall()  const {
  return (u);
}
/** return X-velocity of downsampled particles */
double *Particles3Dcomm::getUd(long long npd)  const {

  long long counter = 0;
  for (long long ip=0; ip<nop; ip+=ParticlesDownsampleFactor) {
	  ud[counter] = u[ip];
	  counter++;
  }
  return (ud);
}
/** get Y-velocity of particle with label indexPart */
double *Particles3Dcomm::getVall()  const {
  return (v);
}
/** return Y-velocity of downsampled particles */
double *Particles3Dcomm::getVd(long long npd)  const {

  long long counter = 0;
  for (long long ip=0; ip<nop; ip+=ParticlesDownsampleFactor) {
	  vd[counter] = v[ip];
	  counter++;
  }
  return (vd);
}
/**get Z-velocity of particle with label indexPart */
double *Particles3Dcomm::getWall()  const {
  return (w);
}
/** return Z-velocity of downsampled particles */
double *Particles3Dcomm::getWd(long long npd)  const {

  long long counter = 0;
  for (long long ip=0; ip<nop; ip+=ParticlesDownsampleFactor) {
	  wd[counter] = w[ip];
	  counter++;
  }
  return (wd);
}
/**get ID of particle with label indexPart */
long long *Particles3Dcomm::getParticleIDall()  const {
  return (partID);
}
/**get proc of particle with label indexPart */
long long *Particles3Dcomm::getParticleRankall()  const {
  return (partRank);
}
/** return local electric field array */
double *Particles3Dcomm::getExall()  const {
  return (partEx);
}
double *Particles3Dcomm::getEyall()  const {
  return (partEy);
}
double *Particles3Dcomm::getEzall()  const {
  return (partEz);
}
/** return local magnetic field array */
double *Particles3Dcomm::getBxall()  const {
  return (partBx);
}
double *Particles3Dcomm::getByall()  const {
  return (partBy);
}
double *Particles3Dcomm::getBzall()  const {
  return (partBz);
}
/**get charge of all particles */
double *Particles3Dcomm::getQall()  const {
  return (q);
}
/**get charge of downsampled particles */
double *Particles3Dcomm::getQd(long long npd)  const {

  long long counter = 0;
  for (long long ip=0; ip<nop; ip+=ParticlesDownsampleFactor) {
	  qd[counter] = q[ip];
	  counter++;
  }
  return (qd);
}

/** return X-coordinate of particle array as reference */
double *& Particles3Dcomm::getXref() {
  return (x);
}
/** return Y-coordinate  of particle array as reference */
double *& Particles3Dcomm::getYref() {
  return (y);
}
/** return Z-coordinate  of particle array as reference */
double *& Particles3Dcomm::getZref() {
  return (z);
}
/** get X-velocity of particle with label indexPart as reference */
double *& Particles3Dcomm::getUref() {
  return (u);
}
/** get Y-velocity of particle with label indexPart as reference */
double *& Particles3Dcomm::getVref() {
  return (v);
}
/**get Z-velocity of particle with label indexPart as reference */
double *& Particles3Dcomm::getWref() {
  return (w);
}
/**get charge of particle with label indexPart as reference */
double *& Particles3Dcomm::getQref() {
  return (q);
}
/** return X-coordinate of particle with index indexPart */
double Particles3Dcomm::getX(long long indexPart)  const {
  return (x[indexPart]);
}
/** return Y-coordinate  of particle with index indexPart */
double Particles3Dcomm::getY(long long indexPart)  const {
  return (y[indexPart]);
}
/** return Y-coordinate  of particle with index indexPart */
double Particles3Dcomm::getZ(long long indexPart)  const {
  return (z[indexPart]);
}
/** get u (X-velocity) of particle with label indexPart */
double Particles3Dcomm::getU(long long indexPart)  const {
  return (u[indexPart]);
}
/** get v (Y-velocity) of particle with label indexPart */
double Particles3Dcomm::getV(long long indexPart)  const {
  return (v[indexPart]);
}
/**get w (Z-velocity) of particle with label indexPart */
double Particles3Dcomm::getW(long long indexPart)  const {
  return (w[indexPart]);
}
/**get ID of particle with label indexPart */
long long Particles3Dcomm::getParticleID(long long indexPart)  const {
  return (partID[indexPart]);
}
/**get ID of particle with label indexPart */
long long Particles3Dcomm::getParticleRank(long long indexPart)  const {
  return (partRank[indexPart]);
}
/**get charge of particle with label indexPart */
double Particles3Dcomm::getQ(long long indexPart)  const {
  return (q[indexPart]);
}
/** return the number of downsampled particles */
long long Particles3Dcomm::getNOPd()  const {
  long long nopd = nop/ParticlesDownsampleFactor;
  return (nopd);
}
/** return the number of particles */
long long Particles3Dcomm::getNOP()  const {
  return (nop);
}
/** return the Kinetic energy */
double Particles3Dcomm::getKe() {
  double localKe = 0.0;
  double totalKe = 0.0;
  double gn;
  if (Lagrangian == 0) {
    if (Relativistic) {
      for (long long i = 0; i < nop; i++) {
        gn = sqrt(1.+(u[i]*u[i]+v[i]*v[i]+w[i]*w[i])/c/c);
        localKe += (q[i] / qom) * (gn - 1.) * c*c;
      }
    }
    else {
      for (long long i = 0; i < nop; i++) {
        localKe += .5 * (q[i] / qom) * (u[i] * u[i] + v[i] * v[i] + w[i] * w[i]);
      }
    }
  } else {
    for (long long i = 0; i < nop; i++) {
      double vx = u[i] + u_bulk;
      double vy = v[i] + v_bulk;
      double vz = w[i] + w_bulk;
      localKe += .5 * (q[i] / qom) * (vx*vx + vy*vy + vz*vz);
    }

  }
  MPI_Allreduce(&localKe, &totalKe, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalKe);
}

/** return the Kinetic energy */
double Particles3Dcomm::getLocalKe(int np0, int np1) {
  double localKe = 0.0;
  if (Lagrangian == 0) {
    for (long long i = np0; i < np1; i++) {
      localKe += .5 * (q[i] / qom) * (u[i] * u[i] + v[i] * v[i] + w[i] * w[i]);
    }
  } else {
    for (long long i = np0; i < np1; i++) {
      double vx = u[i] + u_bulk;
      double vy = v[i] + v_bulk;
      double vz = w[i] + w_bulk;
      localKe += .5 * (q[i] / qom) * (vx*vx + vy*vy + vz*vz);
    }

  }
  return (localKe);
}
/** return the total momentum */
double Particles3Dcomm::getP() {
  double localP = 0.0;
  double totalP = 0.0;
  if (Lagrangian == 0) {
    for (long long i = 0; i < nop; i++)
      localP += (q[i] / qom) * sqrt(u[i] * u[i] + v[i] * v[i] + w[i] * w[i]);
  } else {
    for (long long i = 0; i < nop; i++) {
      double vx = u[i] + u_bulk;
      double vy = v[i] + v_bulk;
      double vz = w[i] + w_bulk;
      localP += (q[i] / qom) * sqrt(vx*vx + vy*vy + vz*vz);
    }

  }
  MPI_Allreduce(&localP, &totalP, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalP);
}

/** return the Kinetic energy removed from the system*/
double Particles3Dcomm::getKremoved() {
  double localK = K_removed;
  double totalK = 0.0;
  MPI_Allreduce(&localK, &totalK, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalK);
}

/** return the Kinetic energy removed from the system*/
double Particles3Dcomm::getQremoved() {
  double localQ = Q_removed;
  double totalQ = 0.0;
  MPI_Allreduce(&localQ, &totalQ, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalQ);
}

/** return the highest kinetic energy */
double Particles3Dcomm::getMaxVelocity() {
  double localVel = 0.0;
  double maxVel = 0.0;
  for (long long i = 0; i < nop; i++)
    localVel = max(localVel, sqrt(u[i] * u[i] + v[i] * v[i] + w[i] * w[i]));
  MPI_Allreduce(&localVel, &maxVel, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return (maxVel);
}


/** get energy spectrum */
double *Particles3Dcomm::getVelocityDistribution(int nBins, double minVel, double maxVel) {
  double *f = new double[nBins];
  for (int i = 0; i < nBins; i++) f[i] = 0.0;
  double Vel = 0.0;
  int bin = 0;
  if (!Relativistic) { // Nonrelativistic simulations
    double dv = maxVel / double(nBins);
    for (long long i = 0; i < nop; i++) {
      Vel = sqrt(u[i] * u[i] + v[i] * v[i] + w[i] * w[i]);
      bin = int (floor(Vel / dv));
      if (bin >= nBins)
        f[nBins - 1] += fabs(q[i]);
      else
        f[bin] += fabs(q[i]);
    }
  }
  else { // Relativistic simulations: logspace u distribution
    double *uDist, *du;
    uDist = new double[nBins];
    du = new double[nBins-1];
    for (int iu=0; iu<nBins; iu++)  
      uDist[iu] = pow(10.0,double(iu)*1.0/(double(nBins)-1.0)*(log10(maxVel)-log10(minVel))+log10(minVel));
    for (int iu=0; iu<nBins-1; iu++)
      du[iu] = uDist[iu+1] - uDist[iu];

    for (long long i = 0; i < nop; i++) {
      Vel = sqrt(u[i] * u[i] + v[i] * v[i] + w[i] * w[i]);
      bin = floor((log10(Vel)-log10(minVel))/((log10(maxVel)-log10(minVel))/double(nBins-1)));
      if (bin>=0 && bin<nBins-1)
        f[bin] += fabs(q[i])/du[bin];
    }
  }

  MPI_Allreduce(MPI_IN_PLACE, f, nBins, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

  return f;
}

/** return the total charge */
double Particles3Dcomm::getTotalCharge() {
  double localQ = 0.0;
  double totalQ = 0.0;
  for (long long i = 0; i < nop; i++)
    localQ += q[i];
  MPI_Allreduce(&localQ, &totalQ, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  return (totalQ);
}

/** return the total number of particles */
long long Particles3Dcomm::getTotalNumPart() {
  long long localN = 0.0;
  long long totalN = 0.0;
  localN = nop;
  MPI_Allreduce(&localN, &totalN, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  return (totalN);
}


/** print particles info */
void Particles3Dcomm::Print(VirtualTopology3D * ptVCT) const {
  cout << endl;
  cout << "Number of Particles: " << nop << endl;
  cout << "Subgrid (" << ptVCT->getCoordinates(0) << "," << ptVCT->getCoordinates(1) << "," << ptVCT->getCoordinates(2) << ")" << endl;
  cout << "Xin = " << xstart << "; Xfin = " << xend << endl;
  cout << "Yin = " << ystart << "; Yfin = " << yend << endl;
  cout << "Zin = " << zstart << "; Zfin = " << zend << endl;
  cout << "Number of species = " << ns << endl;
  for (long long i = 0; i < nop; i++)
    cout << "Particles #" << i << " x=" << x[i] << " y=" << y[i] << " z=" << z[i] << " u=" << u[i] << " v=" << v[i] << " w=" << w[i] << endl;
  cout << endl;
}
/** print just the number of particles */
void Particles3Dcomm::PrintNp(VirtualTopology3D * ptVCT)  const {
  cout << endl;
  cout << "Number of Particles of species " << ns << ": " << nop << endl;
  cout << "Subgrid (" << ptVCT->getCoordinates(0) << "," << ptVCT->getCoordinates(1) << "," << ptVCT->getCoordinates(2) << ")" << endl;
  cout << endl;
}

/** Mirrors particles as if mirroring along the field lines took place */
void Particles3Dcomm::mirror(VirtualTopology3D * ptVCT, double xp, double yp, double zp, double up, double vp, double wp, double bxp, double byp, double bzp){
    double upar;

	// Left boundary in x (mirroring if bcPfaceXleft =3 and non periodic)
	if(ptVCT->getXleft_neighbor_P() == MPI_PROC_NULL && bcPfaceXleft == 3 && xp <  dx && up < 0.0 ){
		upar = abs(up * bxp + vp * byp + wp * bzp);
		upar = upar / (bxp * bxp + byp * byp + bzp * bzp);
		up += 2.0 * upar * bxp ;
		vp += 2.0 * upar * byp ;
		wp += 2.0 * upar * bzp ;
	}

	// Left boundary in x (mirroring if bcPfaceXleft =3 and non periodic)
	if(ptVCT->getXright_neighbor_P() == MPI_PROC_NULL && bcPfaceXright == 3 && xp > Lx - dx && up > 0.0 ){
		upar = abs(up * bxp + vp * byp + wp * bzp);
		upar = upar / (bxp * bxp + byp * byp + bzp * bzp);
		up += 2.0 * upar * bxp ;
		vp += 2.0 * upar * byp ;
		wp += 2.0 * upar * bzp ;
	}
}

