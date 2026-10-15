/*******************************************************************************************
  Particles3D.cpp  -  Class for particles of the same species, in a 3D space and 3component velocity
  -------------------
developers: Stefano Markidis, Giovanni Lapenta
 ********************************************************************************************/


#include <iostream>
#include <math.h>
#include "../include/KappaHarrisSolver.h"
#include "VirtualTopology3D.h"
#include "VCtopology3D.h"
#include "Collective.h"
#include "Collective.h"
#include "Basic.h"
#include "BcParticles.h"
#include "Grid3DCU.h"
#include "EMfields3D.h"
#include "MPIdata.h"
#include <time.h>       /* time */

#include "Particles3D.h"


#include "hdf5.h"
#include <complex>

using std::cout;
using std::cerr;
using std::endl;

#define min(a,b) (((a)<(b))?(a):(b));
#define max(a,b) (((a)>(b))?(a):(b));
#define MIN_VAL   1E-16
// particles processed together
#define P_SAME_TIME 2

/**
 * 
 * Class for particles of the same species
 * @date Fri Jun 4 2009
 * @author Stefano Markidis, Giovanni Lapenta
 * @version 2.0
 *
 */


/** constructor */
Particles3D::Particles3D() {
  // see allocate(int species, Collective* col, VirtualTopology3D* vct, Grid* grid)
  //
    // see allocate(int species, Collective* col, VirtualTopology3D* vct, Grid* grid)
    //

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    long long seed = (rank+1)*20 + ns;
    //long long seed = (rank+1)*20 + ns +time(NULL);
    srand(seed);
    srand48(seed);
    // kappa will be initialized during allocate()

  
}
/** deallocate particles */
Particles3D::~Particles3D() {
  delete[]x;
  delete[]y;
  delete[]z;
  delete[]u;
  delete[]v;
  delete[]w;
  delete[]q;
}

/** SECH^2 up to arbitrary precision */
double SECHSQR(double x) {
  double y, res;

  if (fabs(x)>354.0) {
    res = 1.31e-307;
  }
  else {                                                                                    
    y = 1.0/cosh(x);
    res = y*y;
  }
  return res;
}          

//unsigned int solveP3(double *x,double a,double b,double c) {
// 
//  double a2 = a*a;
//  double q  = (a2 - 3*b)/9;
//  double r  = (a*(2*a2-9*b) + 27*c)/54;
//  double r2 = r*r;
//  double q3 = q*q*q;
//  double A,B;
//  if (r2<q3) {
//    double t=r/sqrt(q3);
//    if( t<-1) t=-1;
//    if( t> 1) t= 1;
//    t=acos(t);
//    a/=3; q=-2*sqrt(q);
//    x[0]=q*cos(t/3)-a;
//    x[1]=q*cos((t+(2.0*M_PI))/3)-a;
//    x[2]=q*cos((t-(2.0*M_PI))/3)-a;
//    return 3;
//  }
//  else {
//    A =-pow(fabs(r)+sqrt(r2-q3),1./3);
//    if( r<0 ) A=-A;
//    B = (0==A ? 0 : q/A);
//    
//    a/=3;
//    x[0] =(A+B)-a;
//    x[1] =-0.5*(A+B)-a;
//    x[2] = 0.5*sqrt(3.)*(A-B);
//    if(fabs(x[2])<1.e-12) { x[2]=x[1]; return 2; }
//    
//    return 1;
//  }
//}
//
///** Solve quartics */
//std::complex<double>* solve_quartic(double a, double b, double c, double d) {
// 
//  double a3 = -b;
//  double b3 =  a*c -4.*d;
//  double c3 = -a*a*d - c*c + 4.*b*d;
//  
//  // cubic resolvent
//  // y^3 − b*y^2 + (ac−4d)*y − a^2*d−c^2+4*b*d = 0
//  
//  double x3[3];
//  unsigned int iZeroes = solveP3(x3, a3, b3, c3);
//  
//  double q1, q2, p1, p2, D, sqD, y;
//  
//  y = x3[0];
//  // THE ESSENCE - choosing Y with maximal absolute value !
//  if(iZeroes != 1)
//  {
//  	if(fabs(x3[1]) > fabs(y)) y = x3[1];
//  	if(fabs(x3[2]) > fabs(y)) y = x3[2];
//  }
//  
//  // h1+h2 = y && h1*h2 = d  <=>  h^2 -y*h + d = 0    (h === q)
//  
//  D = y*y - 4*d;
//  if(fabs(D) < 1.e-12) //in other words - D==0
//  {
//  	q1 = q2 = y * 0.5;
//  	// g1+g2 = a && g1+g2 = b-y   <=>   g^2 - a*g + b-y = 0    (p === g)
//  	D = a*a - 4*(b-y);
//  	if(fabs(D) < 1.e-12) //in other words - D==0
//  		p1 = p2 = a * 0.5;
//  
//  	else
//  	{
//  		sqD = sqrt(D);
//  		p1 = (a + sqD) * 0.5;
//  		p2 = (a - sqD) * 0.5;
//  	}
//  }
//  else
//  {
//  	sqD = sqrt(D);
//  	q1 = (y + sqD) * 0.5;
//  	q2 = (y - sqD) * 0.5;
//  	// g1+g2 = a && g1*h2 + g2*h1 = c       ( && g === p )  Krammer
//  	p1 = (a*q1-c)/(q1-q2);
//  	p2 = (c-a*q2)/(q1-q2);
//  }
//
//  std::complex<double>* retval = new std::complex<double>[4];
//
//  // solving quadratic eq. - x^2 + p1*x + q1 = 0
//  D = p1*p1 - 4*q1;
//  if (D < 0.0) {
//    retval[0].real( -p1 * 0.5 );
//    retval[0].imag( sqrt(-D) * 0.5 );
//    retval[1] = std::conj(retval[0]);
//  }
//  else {
//    sqD = sqrt(D);
//    retval[0].real( (-p1 + sqD) * 0.5 );
//    retval[1].real( (-p1 - sqD) * 0.5 );
//  }
//  
//  // solving quadratic eq. - x^2 + p2*x + q2 = 0
//  D = p2*p2 - 4*q2;
//  if (D < 0.0) {
//    retval[2].real( -p2 * 0.5 );
//    retval[2].imag( sqrt(-D) * 0.5 );
//    retval[3] = std::conj(retval[2]);
//  }
//  else {
//    sqD = sqrt(D);
//    retval[2].real( (-p2 + sqD) * 0.5 );
//    retval[3].real( (-p2 - sqD) * 0.5 );
//  }
//  
//  return retval;
//}


/** Function to build a Maxwell-Juttner distribution */
void GenerateMaxwellJuttner(double * upx, double * upy, double * upz, double theta, double gammaDrift, int dirDrift) {

  double eta = 1.45; // Rejection factor
  double g = sqrt(0.5*M_PI*theta*theta*theta);
  double h = 2.*theta*theta*theta;
  double fg = g/(g+h);
  double fh = h/(g+h);

  double betaDrift = 0.0;
  double uDrift    = 0.0;
  if (gammaDrift > 1.0) {
    uDrift = double(abs(dirDrift)/dirDrift) * sqrt(gammaDrift*gammaDrift - 1.0);
    betaDrift = uDrift / gammaDrift;
  }
  
  double rs[8];
  for (int i=0; i<8; i++) rs[i] = rand()/(double)RAND_MAX;
  bool reject = true;
  // Generate a random kinetic energy w = sqrt{u^2+1} - 1                                         
  // in the frame of drift.
  double w, pq;
  while (reject) {
    w = -theta;
    if (rs[3] < fg) w = w * (log(rs[0]) + log(rs[1])*pow(cos(2.*M_PI*rs[2]),2.0));
    else            w = w * log(rs[0]*rs[1]*rs[2]);
    pq = (w+1.0)*sqrt(w*(w+2.0)) / (sqrt(2.0*w) + w*w);
    if (pq >= rs[4] * eta)       reject = false; // w is the result we want
    else for (int i=0; i<5; i++) rs[i] = rand()/(double)RAND_MAX; // w is rejected -- regenerate
  }
  
  // find gamma and |u| in frame of drift                                                         
  double u0 = 1. + w;
  double uMag = sqrt(w*(w+2.));
  // find direction
  double phi = 2.0*M_PI * rs[5];
  double u1 = (2.0 * rs[6] - 1.0) * uMag;
  if (rs[7]*u0 < -betaDrift*u1) u1 = -u1;
  double uPerp = sqrt(uMag*uMag - u1*u1);
  double u2 = uPerp * cos(phi);
  double u3 = uPerp * sin(phi);

  // Boost back to simulation frame
  if (abs(dirDrift)==1) {
    *upx = gammaDrift * u1 + uDrift * u0;
    *upy = u2;
    *upz = u3;
  }
  else if (abs(dirDrift)==2) {
    *upy = gammaDrift * u1 + uDrift * u0;
    *upx = u2;
    *upz = u3;
  }
  else if (abs(dirDrift)==3) {
    *upz = gammaDrift * u1 + uDrift * u0;
    *upx = u2;
    *upy = u3;
  }
  else {
    *upx = u1;
    *upy = u2;
    *upz = u3;
  }
}

/** particles are uniformly distributed with zero velocity   */
void Particles3D::uniform_background(Grid * grid, Field * EMf) {
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
              u[counter] = 0.0;
              v[counter] = 0.0;
              w[counter] = 0.0;
              q[counter] = (qom / fabs(qom)) * (EMf->getRHOcs(i, j, k, ns) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }
              counter++;
            }


  cout << "Velocity Maxwellian Distribution " << endl;
}
/** Initialize particles with a constant velocity in dim direction. Depending on the value of dim:
  <ul>
  <li> dim = 0 --> constant velocity on X direction </li>
  <li> dim = 1 --> constant velocity on Y direction </li>
  <li> dim = 2 --> constant velocity on Z direction </li>
  </ul>

*/
void Particles3D::constantVelocity(double vel, int dim, Grid * grid, Field * EMf) {
  switch (dim) {
    case 0:
      for (long long i = 0; i < nop; i++)
        u[i] = vel, v[i] = 0.0, w[i] = 0.0;
      break;
    case 1:
      for (long long i = 0; i < nop; i++)
        u[i] = 0.0, v[i] = vel, w[i] = 0.0;
      break;
    case 2:
      for (long long i = 0; i < nop; i++)
        u[i] = 0.0, v[i] = 0.0, w[i] = vel;
      break;

  }

}

/** Relativistic Maxellian random velocity and uniform spatial distribution */
void Particles3D::MaxwellJuttner(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col) {

  /* initialize random generator with different seed on different processor */
  srand(vct->getCartesian_rank() + 2 + ns);

  double rho0  = rhoINIT/(4.0*M_PI);
  double upx, upy, upz;
  double th0 = uth;
  double g0x = u0;
  double g0y = v0;
  double g0z = w0;
  double g0;
  int g0dir;
  if (fabs(g0x) > 1.0) {
    g0dir = int(fabs(g0x)/g0x) * 1;
    g0 = fabs(g0x);
  }
  else if (fabs(g0y) > 1.0) {
    g0dir = int(fabs(g0y)/g0y) * 2;
    g0 = fabs(g0y);
  }
  else if (fabs(g0z) > 1.0) {
    g0dir = int(fabs(g0z)/g0z) * 3;
    g0 = fabs(g0z);
  }
  else {
    g0 = 1.0;
    g0dir = 0;
  }

  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / double(npcelx)) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / double(npcely)) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / double(npcelz)) + grid->getZN(i, j, k);
              // q = charge
              q[counter] = (qom / fabs(qom)) * rho0 / double(npcel) / grid->getInvVOLc(i,j,k);
              // velocity from MJ distribution
	      GenerateMaxwellJuttner(&upx, &upy, &upz, th0, g0, g0dir);
              u[counter] = upx;
              v[counter] = upy;
              w[counter] = upz;
//              if (TrackParticleID)
//                ParticleID[counter] = counter * (unsigned long) pow(10.0, BirthRank[1]) + BirthRank[0];
              counter++;
            }
  nop = counter;
  fixPosition();
}

/* For relativistic double Harris with pairs: */
/* Maxwellian background, drifting particles in the sheets*/
void Particles3D::DoubleHarrisRel_pairs(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col) {

  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  const double sigma = input_param[0];
  const double eta = input_param[1];
  const double dCS = input_param[2];
  const double perturb_amp = input_param[3];
  const double guideField_ratio = input_param[4];
  double thb = col->getUth(0);
  double rho0  = rhoINIT/(4.0*M_PI);
  double B0x = sqrt(sigma*4.0*M_PI*rho0*2.0);
  double rhoCS = eta*rho0;
  double w0CS = B0x/(2.0*4.0*M_PI*rhoCS*dCS/c);
  double g0CS = 1.0/sqrt(1.0-w0CS*w0CS);
  double thCS = B0x*B0x/(2.0*4.0*M_PI*2.0*rhoCS)*g0CS;
  double y12=Ly/2.0;
  double y14=Ly/4.0;
  double y34=3.0*Ly/4.0;

  double upx, upy, upz;
  double fs;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
    
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / double(npcelx)) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / double(npcely)) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / double(npcelz)) + grid->getZN(i, j, k);
              
              // Distinguish between background and drifting species
              if (ns < 2) {
		// Charge
		q[counter] = (qom / fabs(qom)) * rho0 / double(npcel) / grid->getInvVOLc(i,j,k);
		
		// Velocity from (relativistic) nondrifting Maxwellian
                GenerateMaxwellJuttner(&upx, &upy, &upz, thb, 1.0, 0);
	      }
              else {
                if (y[counter]<y12) fs = SECHSQR((y[counter]-y14)/dCS);
		else                fs = SECHSQR((y[counter]-y34)/dCS);
	       
		// Skip this particle if weight is too small
	       	if (fabs(fs)<1.e-8) continue;

		// Charge
		q[counter] = (qom / fabs(qom)) * rhoCS / double(npcel) * fs / grid->getInvVOLc(i,j,k);

		// Velocity from (relativistic) drifting Maxwellian
                if (qom<0.) GenerateMaxwellJuttner(&upx, &upy, &upz, thCS, g0CS, -3);
		else        GenerateMaxwellJuttner(&upx, &upy, &upz, thCS, g0CS, 3);
		// Flip sign of drift velocity component for particles in the second layer
                if (y[counter] > y12) {
		  upx = -upx;
		  upy = -upy;
		  upz = -upz;
		}
	      }
		              
              // Store 4-velocity
              u[counter] = upx;
              v[counter] = upy;
              w[counter] = upz;
              
              counter++;
            }
      }
  nop = counter;
  fixPosition();
}

/* For relativistic double Harris with ions+electrons: */
/* Maxwellian background, drifting particles in the sheets*/
void Particles3D::DoubleHarrisRel_ionel(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col) {

  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  const double sigmai = input_param[0];
  const double eta = input_param[1];
  const double dCS = input_param[2]; 
  const double perturb_amp = input_param[3];
  const double guideField_ratio = input_param[4];
  double thbi = col->getUth(1);
  double thbe = col->getUth(0);
  double rho0  = rhoINIT/(4.0*M_PI);
  double B0x = sqrt(sigmai*4.0*M_PI*rho0);
  double rhoCS = eta*rho0;
  double w0CS = B0x/(2.0*4.0*M_PI*rhoCS*dCS/c);
  double g0CS = 1.0/sqrt(1.0-w0CS*w0CS);
  double thCSi = B0x*B0x/(2.0*4.0*M_PI*2.0*rhoCS)*g0CS;
  double thCSe = thCSi*fabs(col->getQOM(0));
  double y12=Ly/2.0;
  double y14=Ly/4.0;
  double y34=3.0*Ly/4.0;

  double upx, upy, upz;
  double fs;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
    
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / double(npcelx)) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / double(npcely)) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / double(npcelz)) + grid->getZN(i, j, k);
              
              // Distinguish between background and drifting species
              if (ns < 2) {
		// Charge
		q[counter] = (qom / fabs(qom)) * rho0 / double(npcel) / grid->getInvVOLc(i,j,k);
		
		// Velocity from (relativistic) nondrifting Maxwellian
                if (qom<0.) GenerateMaxwellJuttner(&upx, &upy, &upz, thbe, 1.0, 0);
		else        GenerateMaxwellJuttner(&upx, &upy, &upz, thbi, 1.0, 0);
	      }
              else {
                if (y[counter]<y12) fs = SECHSQR((y[counter]-y14)/dCS);
		else                fs = SECHSQR((y[counter]-y34)/dCS);
	       
		// Skip this particle if weight is too small
	       	if (fabs(fs)<1.e-8) continue;

		// Charge
		q[counter] = (qom / fabs(qom)) * rhoCS / double(npcel) * fs / grid->getInvVOLc(i,j,k);

		// Velocity from (relativistic) drifting Maxwellian
                if (qom<0.) GenerateMaxwellJuttner(&upx, &upy, &upz, thCSe, g0CS, -3);
		else        GenerateMaxwellJuttner(&upx, &upy, &upz, thCSi, g0CS, 3);
		// Flip sign of drift velocity component for particles in the second layer
                if (y[counter] > y12) {
		  upx = -upx;
		  upy = -upy;
		  upz = -upz;
		}
	      }
		              
              // Store 4-velocity
              u[counter] = upx;
              v[counter] = upy;
              w[counter] = upz;
              
              counter++;
            }
      }
  nop = counter;
  fixPosition();
}

/* Relativistic quasi-1D ion-electron shock */
void Particles3D::Shock1D_DoublePeriodic(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col) {

  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  double thb = col->getUth(ns);
  double rho0  = rhoINIT/(4.0*M_PI);
  double u0 = col->getU0(ns);
  double g0 = 1.0/sqrt(1.0-u0*u0);

  double harvest, prob, theta;

  double upx, upy, upz;
  double fs;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
    
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / double(npcelx)) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / double(npcely)) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / double(npcelz)) + grid->getZN(i, j, k);

      	      // Charge
              q[counter] = (qom / fabs(qom)) * rho0 / double(npcel) / grid->getInvVOLc(i,j,k);
              if (col->getRelativistic()) {
                // Velocity from (relativistic) nondrifting Maxwellian
                if (x[counter]<Lx/2.0) GenerateMaxwellJuttner(&upx, &upy, &upz, thb, g0, 1);
                else                   GenerateMaxwellJuttner(&upx, &upy, &upz, thb, g0, -1);
              }
              else {
                harvest = rand() / (double) RAND_MAX;
                prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
                harvest = rand() / (double) RAND_MAX;
                theta = 2.0 * M_PI * harvest;
                if (x[counter]<Lx/2.0) {
                  upx = u0 + uth * prob * cos(theta);
                }
                else {
                  upx = -u0 + uth * prob * cos(theta);
                }
                upy = v0 + vth * prob * sin(theta);
                harvest = rand() / (double) RAND_MAX;
                prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
                harvest = rand() / (double) RAND_MAX;
                theta = 2.0 * M_PI * harvest;
                upz = w0 + wth * prob * cos(theta);
              }         
              // Store 4-velocity
              u[counter] = upx;
              v[counter] = upy;
              w[counter] = upz;
              
              counter++;
            }
      }
  nop = counter;
  fixPosition();
}

/* Quasi-1D double periodic ion-electron shock driven by a piston */
void Particles3D::Shock1D_DoublePiston(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col) {

  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  double thb = col->getUth(ns);
  double rho0  = rhoINIT/(4.0*M_PI);

  double harvest, prob, theta;

  double upx, upy, upz;
  double fs;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
    
        for (int ii = 0; ii < npcelx; ii++) {
          // Skip first cell near Lx/2 so that the sudden appearance of a static piston
          // doesn't cause particles to be shot away
          double xp = (ii + .5) * (dx / double(npcelx)) + grid->getXN(i, j, k);
          if (fabs(xp-Lx/2.0) < 1.5*dx) continue;

          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {

              x[counter] = (ii + .5) * (dx / double(npcelx)) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / double(npcely)) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / double(npcelz)) + grid->getZN(i, j, k);

      	      // Charge
              q[counter] = (qom / fabs(qom)) * rho0 / double(npcel) / grid->getInvVOLc(i,j,k);
              if (col->getRelativistic()) {
                // Velocity from (relativistic) nondrifting Maxwellian
                GenerateMaxwellJuttner(&upx, &upy, &upz, thb, 1.0, 0);
              }
              else {
                harvest = rand() / (double) RAND_MAX;
                prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
                harvest = rand() / (double) RAND_MAX;
                theta = 2.0 * M_PI * harvest;
                upx = u0 + uth * prob * cos(theta);
                upy = v0 + vth * prob * sin(theta);
                harvest = rand() / (double) RAND_MAX;
                prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
                harvest = rand() / (double) RAND_MAX;
                theta = 2.0 * M_PI * harvest;
                upz = w0 + wth * prob * cos(theta);
              }         
              // Store 4-velocity
              u[counter] = upx;
              v[counter] = upy;
              w[counter] = upz;
              
              counter++;
            }
        }
      }
  nop = counter;
  fixPosition();
}

#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial distribution: : All paticles with the same charge (weight) */
void Particles3D::maxwellian(Grid * grid, Field * EMf, VirtualTopology3D * vct) {

  long long seed = (rank + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  double harvest;
  double prob, theta, sign;
  long long counter = 0;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = (int)(npcel*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = Drand48(seed) * dx  + grid->getXN(i, j, k);  
              y[counter] = Drand48(seed) * dy  + grid->getYN(i, j, k);
              z[counter] = Drand48(seed) * dz  + grid->getZN(i, j, k);
              // q = charge
              q[counter] = Qref;
              //q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));

              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[counter] = u0 + uth * prob * cos(theta);
              v[counter] = v0 + vth * prob * sin(theta);
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[counter] = w0 + wth * prob * cos(theta);

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }
      }
   nop = counter;
   fixPosition();
}

#else
/** Maxellian random velocity and uniform spatial distribution */
void Particles3D::maxwellian(Grid * grid, Field * EMf, VirtualTopology3D * vct) {

  long long seed = (rank + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  double harvest;
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              //x[counter] = (ii + 0.5) * (dx / npcelx) + grid->getXN(i, j, k);  
              //y[counter] = (jj + 0.5) * (dy / npcely) + grid->getYN(i, j, k);
              //z[counter] = (kk + 0.5) * (dz / npcelz) + grid->getZN(i, j, k);
              //x[counter] = dx*(rand() / (double) RAND_MAX) + grid->getXN(i, j, k);  
              //y[counter] = dy*(rand() / (double) RAND_MAX) + grid->getYN(i, j, k);
              //z[counter] = dz*(rand() / (double) RAND_MAX) + grid->getZN(i, j, k);
              x[counter] = Drand48(seed)*dx + grid->getXN(i,j,k);
              y[counter] = Drand48(seed)*dy + grid->getYN(i,j,k);
              z[counter] = Drand48(seed)*dz + grid->getZN(i,j,k);
              // q = charge
              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[counter] = u0 + uth * prob * cos(theta);
              v[counter] = v0 + vth * prob * sin(theta);
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[counter] = w0 + wth * prob * cos(theta);

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }
  nop = counter;

  fixPosition();
}
#endif

#ifdef _WITH_SAME_CHARGE_


void Particles3D::kappa(Grid * grid, Field * EMf, VirtualTopology3D * vct) {
  /* initialize random generator with different seed on different processor */
  srand(vct->getCartesian_rank() + 2);
  double harvest;
  double reverser;
  double prob, theta, sign;
  // the following variables should be coming form input file, eventually
  double k_kappa = 2.0;//has to be larger than 1.5
  double apar = uth*uth*2.0*(k_kappa-1.5)/k_kappa;
  double aperp = vth*vth*2.0*(k_kappa-1.5)/k_kappa;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);  //x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);


              // q = charge
              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              // u

              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              harvest = rand() / (double) RAND_MAX;

              double vpar=sqrt(k_kappa*apar*(pow(harvest,-1.0/(k_kappa-0.5))-1.0))*cos(theta);

              harvest = rand() / (double) RAND_MAX;

              double vperp=sqrt(k_kappa*aperp*(1.0+vpar*vpar/(k_kappa*apar+1e-10))*(pow(1.0-harvest,-1.0/k_kappa)-1.0));

              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
 //             if(abs(vpar)>sqrt(apar)*10) cout << "vpar=" << vpar << endl;
 //             if(abs(vperp)>sqrt(aperp)*10) cout << "vperp=" << vperp << endl;

              // Assuming now perp to be x and z and parallel y
              v[counter] = v0 + vperp * cos(theta);

              w[counter] = w0 + vperp * sin(theta);

              u[counter] = u0 + vpar;

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }

  nop = counter;
}

#else

/** Kappa random velocity and uniform spatial distribution */
void Particles3D::kappa(Grid * grid, Field * EMf, VirtualTopology3D * vct) {
  /* initialize random generator with different seed on different processor */
  srand(vct->getCartesian_rank() + 2);
  double harvest;
  double reverser;
  double prob, theta, sign;
  // the following variables should be coming form input file, eventually
  //double k_kappa = 2.0;//has to be larger than 1.5
  double apar = uth*uth*2.0*(k_kappa-1.5)/k_kappa;
  double aperp = vth*vth*2.0*(k_kappa-1.5)/k_kappa;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);  //x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
            // q = charge
              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              // u

              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              harvest = rand() / (double) RAND_MAX;

              double vpar=sqrt(k_kappa*apar*(pow(harvest,-1.0/(k_kappa-0.5))-1.0))*cos(theta);

              harvest = rand() / (double) RAND_MAX;

              double vperp=sqrt(k_kappa*aperp*(1.0+vpar*vpar/(k_kappa*apar+1e-10))*(pow(1.0-harvest,-1.0/k_kappa)-1.0));

              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
 //             if(abs(vpar)>sqrt(apar)*10) cout << "vpar=" << vpar << endl;
 //             if(abs(vperp)>sqrt(aperp)*10) cout << "vperp=" << vperp << endl;
// Assuming now perp to be x and z and parallel y
              v[counter] = v0 + vperp * cos(theta);

              w[counter] = w0 + vperp * sin(theta);

              u[counter] = u0 + vpar;

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }

  nop = counter;
}
#endif
void Particles3D::kappasquare2(Grid * grid, Field * EMf, VirtualTopology3D * vct) {
  /* initialize random generator with different seed on different processor; in the original kappa function there is mismatch between our usual definition of thermal velocity T = mvth^2 and one used in Abdul and Mace. Here we fix the square root issueso that we input
vth in our definition and we obtain kappa distribution */
  
  
  srand(vct->getCartesian_rank() + 2);
  double harvest;
  double reverser;
  double prob, theta, sign;
  // the following variables should be coming form input file, eventually
  //double k_kappa = 2.0;//has to be larger than 1.5

  //double apar = uth*uth*2.0*(k_kappa-1.5)/k_kappa; original version
  //double aperp = vth*vth*2.0*(k_kappa-1.5)/k_kappa; original version
    double apar = uth*uth*(k_kappa-1.5)/k_kappa;
    double aperp = vth*vth*(k_kappa-1.5)/k_kappa;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);  //x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
            // q = charge
              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              // u

              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              harvest = rand() / (double) RAND_MAX;

              double vpar=sqrt(k_kappa*apar*(pow(harvest,-1.0/(k_kappa-0.5))-1.0))*cos(theta);

              harvest = rand() / (double) RAND_MAX;

              double vperp=sqrt(k_kappa*aperp*(1.0+vpar*vpar/(k_kappa*apar+1e-10))*(pow(1.0-harvest,-1.0/k_kappa)-1.0));

              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
 //             if(abs(vpar)>sqrt(apar)*10) cout << "vpar=" << vpar << endl;
 //             if(abs(vperp)>sqrt(aperp)*10) cout << "vperp=" << vperp << endl;
// Assuming now perp to be x and z and parallel y
              v[counter] = v0 + vperp * cos(theta);

              w[counter] = w0 + vperp * sin(theta);

              u[counter] = u0 + vpar;

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }

  nop = counter;
}



#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial distribution: : All paticles with the same charge (weight) */
void Particles3D::maxwellian_jump(Grid * grid, Field * EMf, VirtualTopology3D * vct) {

  double harvest;
  double factore;
  double prob, theta, sign;
  long long counter = 0;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = (int)(npcel*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              // q = charge
              q[counter] = Qref;
              //q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));

              factore = 1.0;
              if(y[counter] - Ly / 2 >0) factore = 0.1;

              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[counter] = u0 + factore * uth * prob * cos(theta);
              v[counter] = v0 + factore * vth * prob * sin(theta);
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[counter] = w0 + factore * wth * prob * cos(theta);

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }
      }
   nop = counter;
}

#else
/** Maxellian random velocity and uniform spatial distribution */
void Particles3D::maxwellian_jump(Grid * grid, Field * EMf, VirtualTopology3D * vct) {

  double harvest;
  double factore;
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              x[counter] = (ii + 0.5) * (dx / npcelx) + grid->getXN(i, j, k);
              y[counter] = (jj + 0.5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + 0.5) * (dz / npcelz) + grid->getZN(i, j, k);
              //x[counter] = dx*(rand() / (double) RAND_MAX) + grid->getXN(i, j, k);
              //y[counter] = dy*(rand() / (double) RAND_MAX) + grid->getYN(i, j, k);
              //z[counter] = dz*(rand() / (double) RAND_MAX) + grid->getZN(i, j, k);
              //x[counter] = Drand48(seed)*dx + grid->getXN(i,j,k);
              //y[counter] = Drand48(seed)*dy + grid->getYN(i,j,k);
              //z[counter] = Drand48(seed)*dz + grid->getZN(i,j,k);
              // q = charge

              factore = 1.0;
              //if(y[counter] - Ly / 2 >0) factore = 0.1;

              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[counter] = u0 + factore * uth * prob * cos(theta);
              v[counter] = v0 + factore * vth * prob * sin(theta);
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[counter] = w0 + factore * wth * prob * cos(theta);

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }
  nop = counter;
}
#endif
/** Force Free initialization (JxB=0) for particles */
void Particles3D::force_free(Grid * grid, Field * EMf, VirtualTopology3D * vct) {


  double harvest, prob, theta;
  long long counter = 0;
  double shaperx, shapery, shaperz;
  double flvx = 1.0, flvy = 1.0, flvz = 1.0;


  /* initialize random generator */
  srand(vct->getCartesian_rank() + 1 + ns);
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              flvx = 1.0;
              flvy = 1.0;
              flvz = 1.0;
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
              // q = charge
              q[counter] = (qom / fabs(qom)) * (EMf->getRHOcs(i, j, k, ns) / npcel) * (1.0 / invVOL);
              shaperx = tanh((y[counter] - Ly / 2) / delta) / cosh((y[counter] - Ly / 2) / delta) / delta;
              shaperz = 1.0 / (cosh((y[counter] - Ly / 2) / delta) * cosh((y[counter] - Ly / 2) / delta)) / delta;
              shapery = shapery;
              // new drift velocity to satisfy JxB=0
              flvx = u0 * flvx * shaperx;
              flvz = w0 * flvz * shaperz;
              flvy = v0 * flvy * shapery;
              u[counter] = c;
              v[counter] = c;
              w[counter] = c;
              while ((fabs(u[counter]) >= c) | (fabs(v[counter]) >= c) | (fabs(w[counter]) >= c)) {
                harvest = rand() / (double) RAND_MAX;
                prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
                harvest = rand() / (double) RAND_MAX;
                theta = 2.0 * M_PI * harvest;
                u[counter] = flvx + uth * prob * cos(theta);
                // v
                v[counter] = flvy + vth * prob * sin(theta);
                // w
                harvest = rand() / (double) RAND_MAX;
                prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
                harvest = rand() / (double) RAND_MAX;
                theta = 2.0 * M_PI * harvest;
                w[counter] = flvz + wth * prob * cos(theta);
              }
              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }
              counter++;
            }

}


/** Maxellian random velocity and uniform spatial distribution, goes with Double GEM */
/*
void Particles3D::MaxwellianDoubleGEM2(Grid * grid, Field * EMf, VirtualTopology3D * vct) {

  long long seed = (rank + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  const double coarsedy= grid->getDY();
  double globaly;
  double shaperz;
  
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
              globaly= grid->getYN(i,j,k)+ coarsedy;
              shaperz= -tanh((globaly - Ly/2)/0.0001);
        
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);  
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
              // q = charge
              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              if (fabs(q[counter]) < 1.e-8) continue; // skip this particle if weight is too small
              // u
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);
              u[counter] = u0 + uth * prob * cos(theta);
              // v
              v[counter] = v0 + vth * prob * sin(theta);
              // w
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);
              w[counter] = w0*shaperz + wth * prob * cos(theta);
              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }


              counter++;
            }

  nop = counter;

}
*/
/** sech^2(z) */
static inline double sech2(double z) { const double s = 1.0 / cosh(z); return s * s; }

/** Mean drift direction of the double Harris populations at a point: (n_lower - n_upper) / (n_lower + n_upper).
 *  Each sheet population drifts uniformly (Harris / Fu-Hau kappa equilibrium), +w0 in the lower sheet
 *  (y = Ly/4) and -w0 in the upper sheet (y = 3Ly/4), so J_s = q_s n_s w0 has the sign of (curl B)_z for
 *  B_x = B0x (-1 + tanh(yB/delta) - tanh(yT/delta)), B0x > 0, when w0 is given as the signed drift velocity
 *  (electrons w0 > 0, ions w0 < 0). */
static inline double HarrisDriftShape(double n_lower, double n_upper) {
  const double n = n_lower + n_upper;
  return (n > 0.0) ? (n_lower - n_upper) / n : 0.0;
}

void Particles3D::MaxwellianDoubleGEM(Grid * grid, Field * EMf, VirtualTopology3D * vct) {
  double shaperz;
    long long seed = (rank+1)*20 + ns;
    
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
          
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
              // Harris drift: +w0 in the lower sheet, -w0 in the upper sheet, weighted by the
              // two sheet densities (w0 is the signed drift velocity of this species)
              shaperz = HarrisDriftShape(sech2((y[counter] - Ly/4)/delta), sech2((y[counter] - 3*Ly/4)/delta));
              // q = charge
              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              // u
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);
              u[counter] = u0 + uth * prob * cos(theta);
              // v
              v[counter] = v0 + vth * prob * sin(theta);
              // w
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);


              w[counter] = w0 * shaperz + wth * prob * cos(theta);
              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }


              counter++;
            }

  nop = counter;
  
}

/**
 * MaxwellianDoubleGEM_QOMCutoff - Optimized particle initialization using charge magnitude cutoff
 * 
 * This method optimizes particle initialization by only creating particles in regions where 
 * the charge magnitude is above a certain threshold (10^-4 of the maximum charge).
 * 
 * Physical Motivation:
 * -------------------
 * In plasma simulations, particles with very small charges contribute negligibly to the overall dynamics
 * while still consuming computational resources. By skipping these low-charge regions, we can focus
 * computational power on physically significant regions.
 * 
 * For typical current sheet profiles using tanh functions, the charge density decreases roughly
 * exponentially with distance from the current sheet. Approximate charge values at different distances:
 * 1. At the current sheet center: charge = maximum
 * 2. At distance 5*delta from sheet: charge ≈ max_charge * 0.0067 (about 0.67%)
 * 3. At distance ~9.2*delta: charge ≈ max_charge * 0.0001 (the 10^-4 QOM threshold)
 * 
 * Comparison with Spatial Optimization:
 * -----------------------------------
 * While the spatial optimization uses a fixed distance from current sheets (typically 3-5*delta),
 * this QOM method uses the actual charge values to determine importance. For well-behaved current
 * sheets, both methods produce similar results, but QOM has these advantages:
 *
 * 1. Edge cases: QOM catches any significant charge concentrations that happen to be far from the
 *    predefined current sheet locations, while spatial filtering would miss these.
 * 
 * 2. Adaptability: If you change your simulation setup (more complex current sheets, different profiles),
 *    the QOM method adapts automatically while spatial requires manual adjustment.
 * 
 * 3. Particles per cell: When changing particles per cell, QOM maintains consistent physical
 *    significance while spatial doesn't adjust.
 * 
 * Implementation:
 * --------------
 * The algorithm uses two passes:
 * 1. First pass: scan the domain to find the maximum charge magnitude
 * 2. Second pass: only create particles in cells where charge magnitude > 10^-4 * max_charge
 this one below:
 */
void Particles3D::MaxwellianDoubleGEM_QOMCutoff(Grid * grid, Field * EMf, VirtualTopology3D * vct) {
  // Get grid spacing info
  double coarsedy = grid->getDY();
  double globaly;
  double shaperz;
  long long seed = (rank+1)*20 + ns;
  
  if (rank == 0) {
    cout << "INFO: Using QOM-based particle optimization" << endl;
    cout << "INFO: Scanning domain to find maximum charge magnitude..." << endl;
  }
  
  // ----------------------------------------------------------------------------
  // FIRST PASS: Scan the entire domain to find maximum charge magnitude
  // ----------------------------------------------------------------------------
  
  double ref_density = 1.0 / (4.0 * M_PI);
  double npcel = npcelx * npcely * npcelz;
  double inv_vol = grid->getInvVOLc(1, 1, 1);
  double max_charge = fabs((qom / fabs(qom)) * (ref_density / npcel) * (1.0 / inv_vol));
  double threshold_factor = 1e-3;  // Try values like 1e-3 or 1e-2 as needed
  double charge_cutoff = threshold_factor * max_charge;

  
  if (rank == 0) {
    cout << "INFO: Maximum charge magnitude found: " << max_charge << endl;
    cout << "INFO: Setting charge cutoff threshold: " << charge_cutoff << " (10^-4 * max)" << endl;
    cout << "INFO: Creating particles only in cells with charge above threshold..." << endl;
  }
  
  // ----------------------------------------------------------------------------
  // SECOND PASS: Create particles only where charge is above threshold
  // ----------------------------------------------------------------------------
  double prob, theta;
  long long counter = 0;
  long long skipped = 0;
  
  for (int i = 1; i < grid->getNXC() - 1; i++) {
    for (int j = 1; j < grid->getNYC() - 1; j++) {
      for (int k = 1; k < grid->getNZC() - 1; k++) {
        // Calculate the charge for this cell
        double cell_charge = (qom / fabs(qom)) * 
                           (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * 
                           (1.0 / grid->getInvVOLc(i,j,k));
        
        // Skip this cell if charge magnitude is below cutoff
        if (fabs(cell_charge) < charge_cutoff) {
          skipped += npcel; // Count all particles that would have been in this cell
          continue;
        }
        
        // Process cells with significant charge
        globaly = grid->getYN(i,j,k) + 0.5 * coarsedy;   // cell centre

        // Harris drift: +w0 in the lower sheet, -w0 in the upper sheet
        shaperz = HarrisDriftShape(sech2((globaly - Ly/4)/delta), sech2((globaly - 3*Ly/4)/delta));
        
        // Create particles in this cell
        for (int ii = 0; ii < npcelx; ii++) {
          for (int jj = 0; jj < npcely; jj++) {
            for (int kk = 0; kk < npcelz; kk++) {
              // Position
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
              
              // Charge - use the pre-calculated charge for all particles in this cell
              q[counter] = cell_charge;
              
              // Velocity components - Maxwell-Boltzmann distribution
              // u component
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);
              u[counter] = u0 + uth * prob * cos(theta);
              
              // v component
              v[counter] = v0 + vth * prob * sin(theta);
              
              // w component
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);
              w[counter] = w0 * shaperz + wth * prob * cos(theta);
              
              // Track particle IDs if needed
              if (TrackParticleID) {
                partID[counter] = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }
              
              counter++;
            }
          }
        }
      }
    }
  }
  
  nop = counter;
  
  // Print summary of the optimization results
  if (rank == 0) {
    double percent_reduction = 100.0 * skipped / (counter + skipped);
    cout << "INFO: QOM-based optimization complete" << endl;
    cout << "INFO: Created " << counter << " particles" << endl;
    cout << "INFO: Skipped " << skipped << " particles (charge below threshold)" << endl;
    cout << "INFO: Particle reduction: " << percent_reduction << "%" << endl;
    
    // Include information about the approximate spatial distance
    // This helps users understand how QOM and spatial filtering relate
    double approx_distance = 9.2 * delta;  // ~9.2*delta corresponds to charge = 10^-4 * max
    cout << "INFO: 10^-4 charge threshold corresponds to approximately " 
         << approx_distance << " distance from current sheets" << endl;
    cout << "INFO: (compared to typical spatial cutoff of " << 3.0 * delta << " to " << 5.0 * delta << ")" << endl;
  }
}

/**
 * KappaDoubleGEM - Corrected kappa-distributed double Harris sheet initializer
 *
 * Fixes applied (relative to original):
 *   1. Velocity sampling uses correct parallel-then-conditional-perpendicular
 *      decomposition, ported from the simple kappa() loader.
 *   2. Parallel CDF exponent: -1/(kappa-0.5)  [was -1/(kappa-1.5)]
 *   3. Perpendicular CDF: conditional on v_parallel, exponent -1/kappa
 *   4. Correct direction mapping:
 *        v_parallel along B (x-direction) -> u,  via 2D speed projection vpar=r*cos(theta)
 *        v_perp in (y,z) plane -> (v, w), with Harris drift shift in w
 *
 * The shifted kappa distribution is:
 *   f(vx,vy,vz) ~ (1 + vx^2/(kappa*apar) + (vy^2+(vz-Vd)^2)/(kappa*aperp))^{-(kappa+1)}
 *
 * The vx (parallel) marginal integrates out to (1+vx^2/(kappa*apar))^{-kappa},
 * independent of the drift Vd.  Sampling vpar = r*cos(theta) where r is the
 * 2D kappa speed (CDF exponent -1/(kappa-0.5)) correctly reproduces this marginal.
 * The drift then enters only as a shift in the w-component of the 2D perp draw.
 */
void Particles3D::KappaDoubleGEM(Grid3DCU * grid, EMfields3D * EMf, VirtualTopology3D * vct) {

  KappaHarrisSolver solver(k_kappa, 100000, 100.0);
  double Bnorm = solver.getAsymptoticB();

  bool isDrift = (fabs(w0) > 0.0 || fabs(u0) > 0.0);

  // Base thermal parameters: a = 2*(kappa-3/2)/kappa * vth^2
  double apar_bg  = uth * uth * 2.0 * (k_kappa - 1.5) / k_kappa;
  double aperp_bg = vth * vth * 2.0 * (k_kappa - 1.5) / k_kappa;

  long long seed = (rank + 1) * 20 + ns;
  double harvest, theta;
  long long counter = 0;

  if (rank == 0) {
    cout << "KappaDoubleGEM (corrected) species " << ns
         << ": isDrift=" << isDrift
         << ", kappa=" << k_kappa
         << ", Bnorm=" << Bnorm
         << ", uth=" << uth
         << ", vth=" << vth << endl;
  }

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {

              x[counter] = (ii + 0.5) * (dx / npcelx) + grid->getXN(i, j, k);
              y[counter] = (jj + 0.5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + 0.5) * (dz / npcelz) + grid->getZN(i, j, k);

              q[counter] = (qom / fabs(qom))
                         * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel)
                         * (1.0 / grid->getInvVOLc(i, j, k));

              double yCoord = y[counter];
              double Z1 = (yCoord - 0.25 * Ly) / delta;
              double Z2 = (yCoord - 0.75 * Ly) / delta;

              // Kappa Harris (Fu & Hau 2005): uniform drift w0 in each sheet, +w0 lower, -w0 upper
              double driftFactor = HarrisDriftShape(solver.getDensity(Z1, 1.0), solver.getDensity(Z2, 1.0));

              // Local thermal parameters (spatially varying for drift species)
              double apar_local, aperp_local;
              if (isDrift) {
                double n1 = solver.getDensity(Z1, 1.0);
                double n2 = solver.getDensity(Z2, 1.0);
                double Y1 = solver.getVectorPotential(fabs(Z1));
                double Y2 = solver.getVectorPotential(fabs(Z2));
                double Tfactor1 = 1.0 + 2.0 * Y1 / k_kappa;
                double Tfactor2 = 1.0 + 2.0 * Y2 / k_kappa;
                double n_total  = n1 + n2;
                double Tfactor  = (n_total > 1e-30)
                                ? (n1 * Tfactor1 + n2 * Tfactor2) / n_total
                                : 0.5 * (Tfactor1 + Tfactor2);
                apar_local  = apar_bg  * Tfactor;
                aperp_local = aperp_bg * Tfactor;
              } else {
                apar_local  = apar_bg;
                aperp_local = aperp_bg;
              }

              // -------------------------------------------------------
              // Step 1: v_parallel along B (x-direction -> u)
              //
              // Sample 2D kappa speed r: f(r) ~ r*(1+r^2/(k*a))^{-(k+1/2)}
              //   CDF inverse: r^2 = k*apar*(U^{-1/(k-0.5)} - 1)
              // Project onto one axis: vpar = r*cos(theta)
              // This gives the correct 1D marginal f(vpar) ~ (1+vpar^2/(k*a))^{-k}
              // -------------------------------------------------------
              harvest = Drand48(seed);
              if (harvest < 1e-10) harvest = 1e-10;
              double vpar_mag = sqrt(k_kappa * apar_local
                              * (pow(harvest, -1.0 / (k_kappa - 0.5)) - 1.0));
              theta = 2.0 * M_PI * Drand48(seed);
              double vpar = vpar_mag * cos(theta);

              // -------------------------------------------------------
              // Step 2: v_perp in (y,z) plane, conditional on v_parallel
              //
              //   r_perp^2 = k*aperp*(1 + vpar^2/(k*apar))*((1-U)^{-1/k} - 1)
              // Assign to (v,w) plane; shift w by the local Harris drift
              // -------------------------------------------------------
              harvest = Drand48(seed);
              if (harvest < 1e-10) harvest = 1e-10;
              double cond_factor = 1.0 + vpar * vpar / (k_kappa * apar_local + 1e-10);
              double vperp = sqrt(k_kappa * aperp_local * cond_factor
                           * (pow(1.0 - harvest, -1.0 / k_kappa) - 1.0));
              theta = 2.0 * M_PI * Drand48(seed);

              u[counter] = u0 + vpar;
              v[counter] = v0 + vperp * cos(theta);
              w[counter] = w0 * driftFactor + vperp * sin(theta);

              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }

  nop = counter;
}

/**
 * KappaDoubleGEM_QOMCutoff - Kappa particle init with charge magnitude cutoff
 *
 * Skips cells where charge density < threshold * max_charge, saving memory
 * and computation in near-vacuum regions far from current sheets.
 * Uses theoretical max charge (single pass, no scan needed).
 */
void Particles3D::KappaDoubleGEM_QOMCutoff(Grid3DCU * grid, EMfields3D * EMf, VirtualTopology3D * vct) {
  // Create solver instance for Kappa Harris sheet
  KappaHarrisSolver solver(k_kappa, 100000, 100.0);
  double Bnorm = solver.getAsymptoticB();

  // Determine if this species is a drift species (has bulk flow)
  bool isDrift = (fabs(w0) > 0.0 || fabs(u0) > 0.0);

  // Pre-compute constants
  const double charge_sign = qom / fabs(qom);
  const double apar_bg  = uth*uth * 2.0 * (k_kappa - 1.5) / k_kappa;
  const double aperp_bg = vth*vth * 2.0 * (k_kappa - 1.5) / k_kappa;
  // exponents: -1/(k-0.5) for vpar (2D speed projection), -1/k for conditional vperp
  const double exp_par  = -1.0 / (k_kappa - 0.5);
  const double exp_perp = -1.0 /  k_kappa;
  const double npcel = npcelx * npcely * npcelz;

  // Charge cutoff: theoretical max from reference density 1/(4pi)
  const double ref_density = 1.0 / (4.0 * M_PI);
  const double inv_vol = grid->getInvVOLc(1, 1, 1);
  const double max_charge = fabs(charge_sign * (ref_density / npcel) * (1.0 / inv_vol));
  const double threshold_factor = 1e-3;
  const double charge_cutoff = threshold_factor * max_charge;

  long long seed = (rank+1)*20 + ns;

  if (rank == 0) {
    cout << "INFO: KappaDoubleGEM with QOM cutoff" << endl;
    cout << "INFO: kappa = " << k_kappa << ", isDrift = " << isDrift
         << ", Bnorm = " << Bnorm
         << ", threshold = " << threshold_factor << " * max_charge" << endl;
  }

  long long counter = 0;
  long long skipped = 0;
  double harvest, theta;

  for (int i = 1; i < grid->getNXC() - 1; i++) {
    for (int j = 1; j < grid->getNYC() - 1; j++) {
      for (int k = 1; k < grid->getNZC() - 1; k++) {
        // Cell charge
        double cell_charge = charge_sign *
                           (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) *
                           (1.0 / grid->getInvVOLc(i,j,k));

        // Skip low-charge cells
        if (fabs(cell_charge) < charge_cutoff) {
          skipped += (long long)npcel;
          continue;
        }

        // Drift computed once per cell, at the cell centre
        double yCell = grid->getYN(i,j,k) + 0.5 * grid->getDY();
        double Z1 = (yCell - 0.25*Ly) / delta;
        double Z2 = (yCell - 0.75*Ly) / delta;
        // uniform drift w0 in each sheet, +w0 lower, -w0 upper
        double driftFactor = HarrisDriftShape(solver.getDensity(Z1, 1.0), solver.getDensity(Z2, 1.0));

        // Compute local thermal parameter (once per cell)
        double apar_local, aperp_local;
        if (isDrift) {
          double n1 = solver.getDensity(Z1, 1.0);
          double n2 = solver.getDensity(Z2, 1.0);
          double Y1 = solver.getVectorPotential(fabs(Z1));
          double Y2 = solver.getVectorPotential(fabs(Z2));
          double Tfactor1 = 1.0 + 2.0 * Y1 / k_kappa;
          double Tfactor2 = 1.0 + 2.0 * Y2 / k_kappa;
          double n_total = n1 + n2;
          double Tfactor;
          if (n_total > 1e-30) {
            Tfactor = (n1 * Tfactor1 + n2 * Tfactor2) / n_total;
          } else {
            Tfactor = 0.5 * (Tfactor1 + Tfactor2);
          }
          apar_local  = apar_bg * Tfactor;
          aperp_local = aperp_bg * Tfactor;
        } else {
          apar_local  = apar_bg;
          aperp_local = aperp_bg;
        }

        for (int ii = 0; ii < npcelx; ii++) {
          for (int jj = 0; jj < npcely; jj++) {
            for (int kk = 0; kk < npcelz; kk++) {
              // Position
              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);

              // Charge
              q[counter] = cell_charge;

              // Step 1: v_parallel along B (x -> u)
              // vpar = r*cos(theta), r from 2D kappa speed CDF (exponent -1/(k-0.5))
              harvest = Drand48(seed);
              if (harvest < 1e-10) harvest = 1e-10;
              double vpar_mag = sqrt(k_kappa * apar_local
                              * (pow(harvest, exp_par) - 1.0));
              theta = 2.0 * M_PI * Drand48(seed);
              double vpar = vpar_mag * cos(theta);

              // Step 2: v_perp in (y,z) plane, conditional on v_parallel (exponent -1/k)
              harvest = Drand48(seed);
              if (harvest < 1e-10) harvest = 1e-10;
              double cond_factor = 1.0 + vpar * vpar / (k_kappa * apar_local + 1e-10);
              double vperp = sqrt(k_kappa * aperp_local * cond_factor
                           * (pow(1.0 - harvest, exp_perp) - 1.0));
              theta = 2.0 * M_PI * Drand48(seed);

              u[counter] = u0 + vpar;
              v[counter] = v0 + vperp * cos(theta);
              w[counter] = w0 * driftFactor + vperp * sin(theta);

              if (TrackParticleID) {
                partID[counter] = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }

              counter++;
            }
          }
        }
      }
    }
  }

  nop = counter;

  if (rank == 0) {
    double percent_reduction = (counter + skipped > 0) ? 100.0 * skipped / (counter + skipped) : 0.0;
    cout << "INFO: Created " << counter << " particles, skipped " << skipped
         << " (" << percent_reduction << "% reduction)" << endl;
  }
}

/** For KAW Turbulence: Maxwellian random velocity, uniform spatial distribution BUT variable number os ppc */
/** Also a perturbation in velocity on top */
void Particles3D::KAWTurbulencePert(Grid * grid, Field * EMf, VirtualTopology3D * vct, double B0x, double mime, double TiTe, bool symmetric) {

  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  // Profile parameters
  double h = 0.2;
  double r = 10.;
  // Magnetic field parameters
  double B0 = B0x;
  double Bm = 2.*B0x;
  double alpha = (Bm-B0)*r/(2.*pow(2*h,r)*pow(1.+pow(2*h,-r),2));
  // Density parameters
  double betam = 0.5;
  double rhom = rhoINIT/4./M_PI;
  double vthi = sqrt(betam*Bm*Bm/2./4./M_PI/rhom);
  double vthe = vthi*sqrt(mime/TiTe);
  double Ptot = Bm*Bm/2./4./M_PI + rhom*(vthi*vthi + vthe*vthe/mime);
  // Perturbation parameters
  double a = Bm/10.;

  double harvest;
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
  
        // Density in this cell
        double rho = fabs(EMf->getRHOcs(i, j, k, ns));
        // Calculate nppc in this cell: it will be scaled according to rho/rhom
        double fs=1.;
        if (symmetric) fs=2.;
        int npcelhere = (int) (double(npcel) * rho/rhom / fs);
        int npcelxhere = (int) sqrt(double(npcelhere));
        int npcelyhere = npcelhere/npcelxhere;
        int npcelzhere = 1;
        for (int ii = 0; ii < npcelxhere; ii++)
          for (int jj = 0; jj < npcelyhere; jj++)
            for (int kk = 0; kk < npcelzhere; kk++) {
              x[counter] = (ii + .5) * (dx / npcelxhere) + grid->getXN(i, j, k);
              y[counter] = (jj + .5) * (dy / npcelyhere) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelzhere) + grid->getZN(i, j, k);
              
              // q = charge
              q[counter] = (qom / fabs(qom)) * (rho / (double(npcelhere)*fs)) * (1.0 / invVOL);

              // Drfit velocities for this particle
              double curlB_z = (Bm-B0)*r*pow(y[counter]-Ly/2.,r-1.)/pow(Ly*h,r)/pow(1.+pow((y[counter]-Ly/2.)/Ly/h,r),2)
                               - 2.*alpha/(Ly/2.)*(y[counter]/(Ly/2.)-1);
              double wdrift = curlB_z/4./M_PI/rho*(qom/fabs(qom)) / (1.+1./mime)*fabs(qom)/mime;
              double curlB_y = a*2.*M_PI/Lx*sin(2.*M_PI/Lx*x[counter]);
              double vdrift = curlB_y/4./M_PI/rho*(qom/fabs(qom)) / (1.+1./mime)*fabs(qom)/mime;
              // Add perturbation
              wdrift -= a*cos(2.*M_PI/Lx*x[counter])/sqrt(4.*M_PI*(1.+1./mime)*rho);
              
              // u
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[counter] = uth * prob * cos(theta);
              // v
              v[counter] = vdrift + vth * prob * sin(theta);
              // w
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[counter] = wdrift + wth * prob * cos(theta);
              
              counter++;

              // Symmetric case: place another particle here
              // Same position, opposite thermal velocity
              if (symmetric) {
                x[counter] = x[counter-1];
                y[counter] = y[counter-1];
                z[counter] = z[counter-1];
                q[counter] = q[counter-1];
                
                u[counter] = -u[counter-1];
                v[counter] = 2.*vdrift - v[counter-1];
                w[counter] = 2.*wdrift - w[counter-1];
               
                counter++;
              }
            }
      }
  nop = counter;
}

void Particles3D::KAWTurbulenceMulti(Grid * grid, Field * EMf, VirtualTopology3D * vct, double B0x, double mime, double TiTe, bool symmetric, double brms) {

  // Profile parameters
  double h = 0.2;
  double r = 20.;
  // Magnetic field parameters
  double B0 = B0x;
  double Bm = 2.*B0x;
  double alpha = (Bm-B0)*r/(2.*pow(2*h,r)*pow(1.+pow(2*h,-r),2));
  // Density parameters
  double betam = 0.7;
  double rhom = rhoINIT/4./M_PI;
  double vthi = sqrt(betam*Bm*Bm/2./4./M_PI/rhom);
  double vthe = vthi*sqrt(mime/TiTe);
  double Ptot = Bm*Bm/2./4./M_PI + rhom*(vthi*vthi + vthe*vthe/mime);
  // Perturbation parameters
  double a = Bm/10.;
  bool kperp = true;
  bool kobl = true;

  // For velocity perturbation: make sure random numbers for phase angles are the same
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

  // Seed for particles
  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  // Initialize particles
  double harvest;
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
  
        double xC = grid->getXC(i, j, k);
        double yC = grid->getYC(i, j, k);
        double xN = grid->getXN(i, j, k);
        double yN = grid->getYN(i, j, k);
        double zN = grid->getZN(i, j, k);

  // Density in this cell
        double rho = fabs(EMf->getRHOcs(i, j, k, ns));
        // Bz in this cell
        double dbz = EMf->getBzc(i, j, k);
        // Calculate nppc in this cell: it will be scaled according to rho/rhom
        double fs=1.;
        if (symmetric) fs=2.;
        int npcelhere = (int) (double(npcel) * rho/rhom / fs);
        int npcelxhere = (int) sqrt(double(npcelhere));
        int npcelyhere = npcelhere/npcelxhere;
        int npcelzhere = 1;
        for (int ii = 0; ii < npcelxhere; ii++)
          for (int jj = 0; jj < npcelyhere; jj++)
            for (int kk = 0; kk < npcelzhere; kk++) {
              x[counter] = (ii + .5) * (dx / npcelxhere) + xN;
              y[counter] = (jj + .5) * (dy / npcelyhere) + yN;
              z[counter] = (kk + .5) * (dz / npcelzhere) + zN;
              
              // q = charge
              q[counter] = (qom / fabs(qom)) * (rho / (double(npcelhere)*fs)) * (1.0 / invVOL);

              // Drift velocities for this particle
              double curlB_z = (Bm-B0)*r*pow(y[counter]-Ly/2.,r-1.)/pow(Ly*h,r)/pow(1.+pow((y[counter]-Ly/2.)/Ly/h,r),2)
                               - 2.*alpha/(Ly/2.)*(y[counter]/(Ly/2.)-1);
              double wdrift = curlB_z/4./M_PI/rho*(qom/fabs(qom)) / (1.+1./mime)*fabs(qom)/mime;
              double curlB_y = a*2.*M_PI/Lx*sin(2.*M_PI/Lx*x[counter]);
              double vdrift = curlB_y/4./M_PI/rho*(qom/fabs(qom)) / (1.+1./mime)*fabs(qom)/mime;
             
              // u
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[counter] = uth * prob * cos(theta);
              // v
              v[counter] = vdrift + vth * prob * sin(theta);
              // w
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[counter] = wdrift + wth * prob * cos(theta);

              // Add superposition of velocity perturbation
              for (int n=-3; n<=3; n++) {
                int ii=n+3;
                double kx = 2.*M_PI/Lx * (double) n;
                if (kobl  && n==0) continue;
                for (int m=-3; m<=3; m++) {
                  int jj=m+3;
                  double ky = 0.;
                  if (kperp) ky = 2.*M_PI/Ly * (double) m;
                  double kn = sqrt((double) n*n+m*m);
                  if (kn>0. && kn<=3.) {
                    w[counter] += cos(kx*xC+ky*yC+phi1[ii][jj])/sqrt(4.*M_PI*(1.+1./mime)*rho)*a/brms;
                    w[counter] -= cos(kx*xC+ky*yC+phi2[ii][jj])/sqrt(4.*M_PI*(1.+1./mime)*rho)*a/brms;
       }
                }
              }
              
              counter++;

              // Symmetric case: place another particle here
              // Same position, opposite thermal velocity
              if (symmetric) {
                x[counter] = x[counter-1];
                y[counter] = y[counter-1];
                z[counter] = z[counter-1];
                q[counter] = q[counter-1];
                
                u[counter] = -u[counter-1];
                v[counter] = 2.*vdrift - v[counter-1];
                w[counter] = 2.*wdrift - w[counter-1];
               
                counter++;
              }
            }
      }
  nop = counter;
}

/*
 *
 * Maxellian random velocity with uniform spatial distribution
 * and velocity profile vx(y) = V_0 tanh(y/L)
 *
*/
void Particles3D::initmaxwellianKHFLR(Collective * col, Grid* grid, Field* EMf, VirtualTopology3D* vct){

//  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
//  srand(seed);
//  srand48(seed);

  double harvest, prob, theta, dx = grid->getDX(),dy = grid->getDY();
  
  //--- Initialisation shear flow
  double udrift; // x-velocity drift (identical for electrons and ions)
  const double Vshear = u0;
  //---------
  
  //--- Initial incompressibe velocity perturbation on the first modes
  double amp_pert = v0;
  double kx_pert;
  double TwoPI =8*atan(1.0);
  kx_pert = TwoPI/Lx;
  double u_pert;
  double v_pert;
  int nbpert = 5; // nb of initial perturbation modes
  double*** phase = newArr3(double,nbpert,2,1);
  double fy_pert;
  double dyfy_pert;
  //---------
  
  //--------------------------------
  //--- Needed for FLR corrections:
  double B0x=col->getB0x();
  double B0y=col->getB0y();
  double B0z=col->getB0z();
  double B0;
  B0=sqrt(B0x*B0x+B0y*B0y+B0z*B0z);  // magnetic field amplitude
  int nspecies=col->getNs(); // get the number of particle species involved in simulation
  
  //--- For FLR corrections (PARAMETERS)
  const double gammae = 1.0;       //--- ISOTHERMAL ELECTRONS
  const double gammaiperp = 2.0;   //--- IONS
  const double gammaipar = 1.0;    //--- IONS
  const double s3 = -1.0;          //--- +/-1 (Here -1 : Ux(y) or 1 : Uy(x))
  const double Omega_ci = B0;      //--- Cf. normalisation qom = 1 for ions
  
  //--- For FLR corrections
  double power;
  double gammabar;
  double betae0, betae0bar;
  double betaiperp0, betaiperp0bar;
  double C0, Cinf;
  double vthperp, vthpar, vthx, vthy;
  double ypos,ay,finf;            //--- Used for centers
  
  double Vthe, Vthi, qome, qomi;
  for (int is=0; is < nspecies; is++){
    if (col->getQOM(is) > 0.0){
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
  double beta; //--- Ion plasma beta from input file parameters //--- ATTENTION ICI beta = beta_i!
  //--- beta = 2.0 * (rho_Li / d_i)**2
  beta = 2.0*(Vthi/B0)*(Vthi/B0);
  
  //--- For ion FLR corrections:
  gammabar  = gammae/gammaiperp - 1.0;
  betaiperp0 = beta;
  betae0 = TeTi*betaiperp0;
  betae0bar = betae0 / (1.0 + betae0 + betaiperp0);
  betaiperp0bar = betaiperp0 / (1.0 + betae0 + betaiperp0);
  C0 = 0.5*s3*betaiperp0bar*Vshear/(Omega_ci*delta);
  Cinf = C0/(1.0 + gammabar*betae0bar);
  //--------------------------------
  
  //--- initialize
  if (vct->getCartesian_rank() ==0){
    cout << "--------------------------------------------------" << endl;
    cout << "    Initialize particles for velocity shear (FLR corrections)   " << endl;
    cout << "--------------------------------------------------" << endl;
    cout << "delta (velocity shear thickness) = " << delta   << endl;
    cout << "Vshear                           = " << Vshear   << endl;
    cout << "Electron thermal velocity        = " << Vthe << endl;
    cout << "Ion thermal velocity             = " << Vthi << endl;
    cout << "Temperature ratio Te/Ti         = " << TeTi << endl;
    cout << "Ion plasma beta                  = " << beta << endl;
    cout << "-----------------------------------" << endl;
    
    cout << " " << endl;
    cout << " No initial mean velocity perturbation: test effect SVP " << endl;
    cout << " " << endl;
  }
  
  long long counter=0;
  
  /* initialize random generator */
  srand (vct->getCartesian_rank()+1+ns);

  // Initialize phase for initial random noise
  for (int iipert=0; iipert < 2; iipert++){
    for (int ipert=0; ipert < nbpert; ipert++){
      // harvest =   rand()/(double)RAND_MAX;
      phase[ipert][iipert][0] = 2.0*M_PI*(0.5*ipert/nbpert+0.5*iipert);
    }
  }
  // phase[0][0][0]=0.0;
  // phase[0][1][0]=0.5*M_PI;

  if (vct->getCartesian_rank() ==0)
    cout << "---- Initialisation loop on particles ----" << endl;

  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              //.******************************
              //--- For ion FLR corrections:
              ypos = grid->getYC(i,j,k);  //--- y-position on centers
              ay = 1.0/pow((cosh((ypos -0.25*Ly)/delta)),2.0) - 1.0/pow((cosh((ypos-0.75*Ly)/delta)),2.0);
              finf = 1.0/(1.0 - Cinf*ay);
              //.******************************
  
              //--- position
              x[counter] = (double(ii) + .5)*(dx/double(npcelx)) + grid->getXN(i,j,k);
              y[counter] = (double(jj) + .5)*(dy/double(npcely)) + grid->getYN(i,j,k);
              z[counter] = (double(kk) + .5)*(dz/double(npcelz)) + grid->getZN(i,j,k);
              //--- Initialize random positions for HPM profiling: //---HPM
              // harvest =   rand()/(double)RAND_MAX;
              // x[counter] = harvest*((npcelx - .5)*(dx/npcelx)) + grid->getXN(i,j,0);
              // harvest =   rand()/(double)RAND_MAX;
              // y[counter] = harvest*((npcely - .5)*(dy/npcely)) + grid->getYN(i,j,0);

              //--- charge
              q[counter] = (qom/fabs(qom))*(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/invVOL);
              
              //--- thermal velocity (should be isotropic in input!!!)
              if (qom < 0) { //--- Electrons
              	vthx = uth;
              	vthy = uth;
              	vthpar = uth;
              }
	      else { //--- Ions
              	power = (gammaiperp-1.0)/(2.0*gammaiperp);
              	vthperp = uth*pow( finf, power );
              	vthx = vthperp*sqrt(1.0+s3*0.5*Vshear/(Omega_ci*delta)*ay);     //--- ion FLR along x
              	vthy = vthperp*sqrt(1.0-s3*0.5*Vshear/(Omega_ci*delta)*ay);     //--- ion FLR along y
              	power = (gammaipar-1.0)/(2.0*gammaiperp); 
              	vthpar  = uth*pow( finf, power ); //--- FLR along z
              }
              
              u[counter] = c;
	      v[counter] = c;
	      w[counter] = c;
              while ((fabs(u[counter])>=c) | (fabs(v[counter])>=c) | (fabs(w[counter])>=c)){
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                //--- u
              	u[counter] = vthx*prob*cos(theta);
                //--- v
                v[counter] = vthy*prob*sin(theta);
                //--- w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = vthpar*prob*cos(theta);
	      }
              
              // add drift velocity
              // udrift = Vshear*(tanh((y[counter] - Ly/2)/delta));
              udrift = Vshear*(tanh((y[counter]-0.25*Ly)/delta) - tanh((y[counter]-0.75*Ly)/delta)-1.0);
              u[counter] += udrift;

              // add initial perturbation on velocity
              // perturbation for y=yL/4
              u_pert = 0.0;
              v_pert = 0.0;
              for (int ipert=1; ipert < (nbpert+1); ipert++){
                u_pert += cos(ipert*kx_pert*x[counter]+phase[ipert-1][0][0]);
                v_pert += (ipert*kx_pert)*sin(ipert*kx_pert*x[counter]+phase[ipert-1][0][0]);
              }
              fy_pert = amp_pert * exp( - (y[counter]-0.25*Ly)*(y[counter]-0.25*Ly) / (delta*delta) );
              dyfy_pert = -2.0*(y[counter]-0.25*Ly)/(delta*delta)*fy_pert;
              u[counter] += dyfy_pert*u_pert;
              v[counter] += fy_pert*v_pert;
              
              // perturbation for y=yL*3/4
              u_pert = 0.0;
              v_pert = 0.0;
              for (int ipert=1; ipert < (nbpert+1); ipert++){
                u_pert += cos(ipert*kx_pert*x[counter]+phase[ipert-1][1][0]);
                v_pert += (ipert*kx_pert)*sin(ipert*kx_pert*x[counter]+phase[ipert-1][1][0]);
              }
              fy_pert   = amp_pert * exp( - ( y[counter]-0.75*Ly)*(y[counter]-0.75*Ly) / (delta*delta) );
              dyfy_pert = -2.0*(y[counter]-0.75*Ly)/(delta*delta)*fy_pert;
              u[counter] += dyfy_pert*u_pert;
              v[counter] += fy_pert*v_pert;

	      if (u[counter] != u[counter]) {
	        //if (vct->getCartesian_rank() == 0) 
		  cout << u[counter] << " " << Vshear << " " << vthx*prob*cos(theta) << endl;
                MPI_Abort(MPI_COMM_WORLD, -1); 
	      }

              //  if (TrackParticleID){
              //    ParticleID[counter]= counter*(unsigned long)pow(10.0,BirthRank[1])+BirthRank[0];
              //    if ( (y[counter] < (0.25*Ly) ) || (y[counter] > (0.75*Ly) ) ) {
              //      ParticleID[counter]=1;
              //    }
	      //    else {
              //      ParticleID[counter]=0;
              //    }
              //  }

              counter++ ;
            }

  delArr3(phase,nbpert,2);
       
  if (vct->getCartesian_rank() ==0)
    cout << "---- End initialisation loop on particles ----" << endl;

  nop=counter;

}

void Particles3D::initmaxwellianKHFLRreflective(Collective * col, Grid* grid, Field* EMf, VirtualTopology3D* vct){

//  long long seed = (vct->getCartesian_rank() + 1)*20 + ns;
//  srand(seed);
//  srand48(seed);

  double harvest, prob, theta, dx = grid->getDX(),dy = grid->getDY();
  
  //--- Initialisation shear flow
  double udrift; // x-velocity drift (identical for electrons and ions)
  const double Vshear = u0;
  //---------
  
  //--- Initial incompressibe velocity perturbation on the first modes
  double amp_pert = v0;
  double kx_pert;
  double TwoPI =8*atan(1.0);
  kx_pert = TwoPI/Lx;
  double u_pert;
  double v_pert;
  int nbpert = 5; // nb of initial perturbation modes
  double*** phase = newArr3(double,nbpert,2,1);
  double fy_pert;
  double dyfy_pert;
  //---------
  
  //--------------------------------
  //--- Needed for FLR corrections:
  double B0x=col->getB0x();
  double B0y=col->getB0y();
  double B0z=col->getB0z();
  double B0;
  B0=sqrt(B0x*B0x+B0y*B0y+B0z*B0z);  // magnetic field amplitude
  int nspecies=col->getNs(); // get the number of particle species involved in simulation
  
  //--- For FLR corrections (PARAMETERS)
  const double gammae = 1.0;       //--- ISOTHERMAL ELECTRONS
  const double gammaiperp = 2.0;   //--- IONS
  const double gammaipar = 1.0;    //--- IONS
  const double s3 = -1.0;          //--- +/-1 (Here -1 : Ux(y) or 1 : Uy(x))
  const double Omega_ci = B0;      //--- Cf. normalisation qom = 1 for ions
  
  //--- For FLR corrections
  double power;
  double gammabar;
  double betae0, betae0bar;
  double betaiperp0, betaiperp0bar;
  double C0, Cinf;
  double vthperp, vthpar, vthx, vthy;
  double ypos,ay,finf;            //--- Used for centers
  
  double Vthe, Vthi, qome, qomi;
  for (int is=0; is < nspecies; is++){
    if (col->getQOM(is) > 0.0){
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
  double beta; //--- Ion plasma beta from input file parameters //--- ATTENTION ICI beta = beta_i!
  //--- beta = 2.0 * (rho_Li / d_i)**2
  beta = 2.0*(Vthi/B0)*(Vthi/B0);
  
  //--- For ion FLR corrections:
  gammabar  = gammae/gammaiperp - 1.0;
  betaiperp0 = beta;
  betae0 = TeTi*betaiperp0;
  betae0bar = betae0 / (1.0 + betae0 + betaiperp0);
  betaiperp0bar = betaiperp0 / (1.0 + betae0 + betaiperp0);
  C0 = 0.5*s3*betaiperp0bar*Vshear/(Omega_ci*delta);
  Cinf = C0/(1.0 + gammabar*betae0bar);
  //--------------------------------
  
  //--- initialize
  if (vct->getCartesian_rank() ==0){
    cout << "--------------------------------------------------" << endl;
    cout << "    Initialize particles for velocity shear (FLR corrections)   " << endl;
    cout << "--------------------------------------------------" << endl;
    cout << "delta (velocity shear thickness) = " << delta   << endl;
    cout << "Vshear                           = " << Vshear   << endl;
    cout << "Electron thermal velocity        = " << Vthe << endl;
    cout << "Ion thermal velocity             = " << Vthi << endl;
    cout << "Temperature ratio Te/Ti         = " << TeTi << endl;
    cout << "Ion plasma beta                  = " << beta << endl;
    cout << "-----------------------------------" << endl;
    
    cout << " " << endl;
    cout << " No initial mean velocity perturbation: test effect SVP " << endl;
    cout << " " << endl;
  }
  
  long long counter=0;
  
  /* initialize random generator */
  srand (vct->getCartesian_rank()+1+ns);

 
  // Initialize phase for initial random noise
  for (int iipert=0; iipert < 2; iipert++){
    for (int ipert=0; ipert < nbpert; ipert++){
      // harvest =   rand()/(double)RAND_MAX;
      phase[ipert][iipert][0] = 2.0*M_PI*(0.5*double(ipert)/double(nbpert)+0.5*double(iipert));
    }
  }
  // phase[0][0][0]=0.0;
  // phase[0][1][0]=0.5*M_PI;

  if (vct->getCartesian_rank() ==0)
    cout << "---- Initialisation loop on particles ----" << endl;

  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              //.******************************
              //--- For ion FLR corrections:
              ypos = grid->getYC(i,j,k);  //--- y-position on centers
              ay = 1.0/pow((cosh((ypos -0.5*Ly)/delta)),2.0);
              finf = 1.0/(1.0 - Cinf*ay);
              //.******************************
  
              //--- position
              x[counter] = (double(ii) + .5)*(dx/double(npcelx)) + grid->getXN(i,j,k);
              y[counter] = (double(jj) + .5)*(dy/double(npcely)) + grid->getYN(i,j,k);
              z[counter] = (double(kk) + .5)*(dz/double(npcelz)) + grid->getZN(i,j,k);
              //--- Initialize random positions for HPM profiling: //---HPM
              // harvest =   rand()/(double)RAND_MAX;
              // x[counter] = harvest*((npcelx - .5)*(dx/npcelx)) + grid->getXN(i,j,0);
              // harvest =   rand()/(double)RAND_MAX;
              // y[counter] = harvest*((npcely - .5)*(dy/npcely)) + grid->getYN(i,j,0);

              //--- charge
              q[counter] = (qom/fabs(qom))*(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/invVOL);
              
              //--- thermal velocity (should be isotropic in input!!!)
              if (qom < 0) { //--- Electrons
              	vthx = uth;
              	vthy = uth;
              	vthpar = uth;
              }
	      else { //--- Ions
              	power = (gammaiperp-1.0)/(2.0*gammaiperp);
              	vthperp = uth*pow( finf, power );
              	vthx = vthperp*sqrt(1.0+s3*0.5*Vshear/(Omega_ci*delta)*ay);     //--- ion FLR along x
              	vthy = vthperp*sqrt(1.0-s3*0.5*Vshear/(Omega_ci*delta)*ay);     //--- ion FLR along y
              	power = (gammaipar-1.0)/(2.0*gammaiperp); 
              	vthpar  = uth*pow( finf, power ); //--- FLR along z
              }
              
              u[counter] = c;
	      v[counter] = c;
	      w[counter] = c;
              while ((fabs(u[counter])>=c) | (fabs(v[counter])>=c) | (fabs(w[counter])>=c)){
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                //--- u
              	u[counter] = vthx*prob*cos(theta);
                //--- v
                v[counter] = vthy*prob*sin(theta);
                //--- w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = vthpar*prob*cos(theta);
	      }
	      if (u[counter] != u[counter]) {
	        //if (vct->getCartesian_rank() == 0) 
		  cout << u[counter] << " vthx " << vthx*prob*cos(theta) << endl;
                MPI_Abort(MPI_COMM_WORLD, -1); 
	      }

              
              // add drift velocity
              // udrift = Vshear*(tanh((y[counter] - Ly/2)/delta));
              udrift = Vshear*(tanh((y[counter]-0.5*Ly)/delta));
              u[counter] += udrift;

	      if (u[counter] != u[counter]) {
	        //if (vct->getCartesian_rank() == 0) 
		  cout << u[counter] << " udrift " << udrift << endl;
                MPI_Abort(MPI_COMM_WORLD, -1); 
	      }


              // add initial perturbation on velocity
              // perturbation for y=yL/2
              u_pert = 1.0;
              v_pert = 1.0;
              for (int ipert=1; ipert < (nbpert+1); ipert++){
                u_pert += cos(ipert*kx_pert*x[counter]+phase[ipert-1][0][0]);
                v_pert += (double(ipert)*kx_pert)*sin(double(ipert)*kx_pert*x[counter]+phase[ipert-1][0][0]);
              }
              fy_pert = amp_pert * exp( - (y[counter]-0.5*Ly)*(y[counter]-0.5*Ly) / (delta*delta) );
              dyfy_pert = -2.0*(y[counter]-0.5*Ly)/(delta*delta)*fy_pert;
              u[counter] += dyfy_pert*u_pert;
              v[counter] += fy_pert*v_pert;
              
	      if (u[counter] != u[counter]) {
	        //if (vct->getCartesian_rank() == 0) 
		  cout << u[counter] << " " << Vshear << " " << vthx*prob*cos(theta) << endl;
                MPI_Abort(MPI_COMM_WORLD, -1); 
	      }

              //  if (TrackParticleID){
              //    ParticleID[counter]= counter*(unsigned long)pow(10.0,BirthRank[1])+BirthRank[0];
              //    if ( (y[counter] < (0.25*Ly) ) || (y[counter] > (0.75*Ly) ) ) {
              //      ParticleID[counter]=1;
              //    }
	      //    else {
              //      ParticleID[counter]=0;
              //    }
              //  }

              counter++ ;
            }

  delArr3(phase,nbpert,2);
       
  if (vct->getCartesian_rank() ==0)
    cout << "---- End initialisation loop on particles ----" << endl;

  nop=counter;

}

/** Maxellian random velocity and uniform spatial distribution, goes with Tangential Discontinuity*/
void Particles3D::MaxwellianTangentialDiscontinuity(Grid * grid, Field * EMf, VirtualTopology3D * vct) {

  long long seed = (rank + 1)*20 + ns;
  srand(seed);
  srand48(seed);

  const double coarsedx = grid->getDX();
  double globalx;
  double uthp, vthp, wthp;
  
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++)
        for (int ii = 0; ii < npcelx; ii++)
          for (int jj = 0; jj < npcely; jj++)
            for (int kk = 0; kk < npcelz; kk++) {
        
        globalx= grid->getXN(i,j,k)+ coarsedx;
        
              double xB =  .25 * Lx;
              double xT =  .75 * Lx;

              x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);  
              y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
              z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
              // q = charge
              q[counter] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              // u
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);
              if (globalx <= xB || globalx >= xT)
                  {
                   uthp = uth;
                   vthp = vth;
                   wthp = wth;
                  }
               else
                  {
                   if (qom < 0) 
                      {
                       uthp = uth * 1.24;
                       vthp = vth * 1.24;
                       wthp = wth * 1.24;
                       // printf("uthp = %f\n ", uthp);
                      }
                   else
                      {
                       uthp = uth * 3.16;
                       vthp = vth * 3.16;
                       wthp = wth * 3.16;
                      }
                  }

              u[counter] = u0 + uthp * prob * cos(theta);
              // v
              v[counter] = v0 + vthp * prob * sin(theta);
              // w
              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
              theta = 2.0 * M_PI * Drand48(seed);
              w[counter] = w0 + wthp * prob * cos(theta);
              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }


              counter++;
            }


  nop = counter;
}





/** Monoenergetic random velocity and uniform spatial distribution */
int Particles3D::monoenergetic_box(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

  /* initialize random generator with different seed on different processor */
  double harvest;
  double prob, theta, sign;
  long long counter=0;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
      for (int kk=0; kk < npcelz; kk++){
              x[counter] = (ii + .5)*(dx/npcelx) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz) + grid->getZN(i,j,k);
              if (fabs(x[counter] - x_center) < L_square/2 && fabs(y[counter] - y_center) < L_square/2 && fabs(z[counter] - z_center) < L_square/2){
                // q = charg
                q[counter] =  (qom/fabs(qom))*(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = multiple*u0 + uth*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = multiple*w0 + wth*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }
                
                counter++ ;
              }
            }
  nop = counter;
  return nop;
}

/** Maxellian random velocity and uniform spatial distribution */
int Particles3D::maxwell_box(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

/* initialize random generator with different seed on different processor */
 

  double harvest;
  double prob, theta, sign;
  long long counter=0;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              x[counter] = (ii + .5)*(dx/npcelx) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz) + grid->getZN(i,j,k);
              if (fabs(x[counter] - x_center) < L_square/2 && fabs(y[counter] - y_center) < L_square/2 && fabs(z[counter] - z_center) < L_square/2){
              // q = charg
              q[counter] =  (qom/fabs(qom))*(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
              if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
              // u
              harvest =   rand()/(double)RAND_MAX;
              prob  = sqrt(-2.0*log(1.0-.999999*harvest));
              harvest =   rand()/(double)RAND_MAX;
              theta = 2.0*M_PI*harvest;
              u[counter] = multiple*u0 + uth*prob*cos(theta);
              // v
              v[counter] = multiple*v0 + vth*prob*sin(theta);
              // w
              harvest =   rand()/(double)RAND_MAX;
              prob  = sqrt(-2.0*log(1.0-.999999*harvest));
              harvest =   rand()/(double)RAND_MAX;
              theta = 2.0*M_PI*harvest;
              w[counter] = multiple*w0 + wth*prob*cos(theta);
              if (TrackParticleID) {
                partID[counter]   = npTracked;
                partRank[counter] = rank;
                npTracked++;
              }


              counter++ ;
              }
            }

  nop = counter;
  return nop;
}

#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial distribution inside a sphere: All paticles with the same charge (weight) */
int Particles3D::maxwell_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

  double harvest;
  double prob, theta, sign;
  long long counter=0;
  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = (int)(npcel*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);  
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = multiple*u0 + uth*prob*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = multiple*w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}

#else
/** Maxellian random velocity and uniform spatial distribution */
int Particles3D::maxwell_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

/* initialize random generator with different seed on different processor */
 
  double harvest;
  double prob, theta, sign;
  long long counter=0;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              x[counter] = (ii + .5)*(dx/npcelx) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  qom/fabs(qom)*fabs(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                //cout << qom <<"  "<< q[counter] << endl;
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = multiple*u0 + uth*prob*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = multiple*w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }
                counter++ ;
              }
            }

  nop = counter;
  return nop;
}
#endif

#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial distribution inside a sphere: All paticles with the same charge (weight) */
int Particles3D::maxwell_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

  double harvest;
  double prob, theta, sign;
  long long counter=0;
  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = (int)(npcel*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);  
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
 
              double dstx = x[counter] - x_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = multiple*u0 + uth*prob*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = multiple*w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}

#else
/** Maxellian random velocity and uniform spatial distribution */
int Particles3D::maxwell_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

/* initialize random generator with different seed on different processor */
 
  double harvest;
  double prob, theta, sign;
  long long counter=0;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              x[counter] = (ii + .5)*(dx/npcelx) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  (qom/fabs(qom))*(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = multiple*u0 + uth*prob*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = multiple*w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
            }

  nop = counter;
  return nop;
}
#endif


#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity injector (sphere): : All paticles with the same charge (weight) */
int Particles3D::inject_maxwell_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center 
                                                                                   , double u0_inj,  double v0_inj,  double w0_inj
                                                                                   , double uth_inj, double vth_inj, double wth_inj)
{

  long long counter=nop;
  double  FourPI =16*atan(1.0);

  double harvest;
  double prob, theta, sign;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * fabs(rhoINJECT/(npcel_inj*FourPI)) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = ceil(npcel_inj*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                harvest =   rand()/(double)RAND_MAX;
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = u0_inj + uth_inj*prob*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = w0_inj + wth_inj*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }

                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}
#else
/** Maxellian random velocity injector (sphere) */
//int Particles3D::inject_maxwell_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col)
int Particles3D::inject_maxwell_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center 
                                                                                   , double u0_inj,  double v0_inj,  double w0_inj
                                                                                   , double uth_inj, double vth_inj, double wth_inj)
{

  long long counter=nop;
  double  FourPI =16*atan(1.0);

  double harvest;
  double prob, theta, sign;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx_inj; ii++)
          for (int jj=0; jj < npcely_inj; jj++)
            for (int kk=0; kk < npcelz_inj; kk++){
              x[counter] = (ii + .5)*(dx/npcelx_inj) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely_inj) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz_inj) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                harvest =   rand()/(double)RAND_MAX;
                // q = charg
                //q[counter] =  (qom/fabs(qom))* rhoINJECT *(1.0/grid->getInvVOLc(i,j,k));
                q[counter] =  (qom/fabs(qom))*fabs(rhoINJECT/(npcel_inj*FourPI))*(1.0/grid->getInvVOLc(i,j,k));
               // if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  //cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<< "  z="<<z[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = u0_inj + uth_inj*prob*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = w0_inj + wth_inj*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              //}
              }
            }
    //cout << nop <<"    "<<counter<< endl;
  nop = counter;
  return nop;
}
#endif

#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity injector (sphere): : All paticles with the same charge (weight) */
int Particles3D::inject_maxwell_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col) {

  double L_square = col->getL_square_inj(ns);
  double x_center = col->getx_center_inj(ns);
  double y_center = col->gety_center_inj(ns);
  double z_center = col->getz_center_inj(ns);
  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);

  long long counter=nop;

  double harvest;
  double prob, theta, sign;
  double  FourPI =16*atan(1.0);

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * fabs(rhoINJECT/(npcel_inj*FourPI)) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = ceil(npcel_inj*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              double dstx = x[counter] - x_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = u0_inj + uth_inj*prob*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = w0_inj + wth_inj*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}
#else
/** Maxellian random velocity injector (sphere) */
int Particles3D::inject_maxwell_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col) {

  double L_square = col->getL_square_inj(ns);
  double x_center = col->getx_center_inj(ns);
  double y_center = col->gety_center_inj(ns);
  double z_center = col->getz_center_inj(ns);
  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);

  long long counter=nop;
  double  FourPI =16*atan(1.0);

  double harvest;
  double prob, theta, sign;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx_inj; ii++)
          for (int jj=0; jj < npcely_inj; jj++)
            for (int kk=0; kk < npcelz_inj; kk++){
              x[counter] = (ii + .5)*(dx/npcelx_inj) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely_inj) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz_inj) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                harvest =   rand()/(double)RAND_MAX;
                // q = charg
                q[counter] =  (qom/fabs(qom))* (rhoINJECT/(npcel_inj*FourPI)) *(1.0/grid->getInvVOLc(i,j,k));
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // u
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                u[counter] = u0_inj + uth_inj*prob*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*prob*sin(theta);
                // w
                harvest =   rand()/(double)RAND_MAX;
                prob  = sqrt(-2.0*log(1.0-.999999*harvest));
                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;
                w[counter] = w0_inj + wth_inj*prob*cos(theta);
                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              //}
              }
            }

  nop = counter;
  return nop;
}
#endif

#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial injection: all particles with the same charge */
int Particles3D::inject_mono_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center 
                                                                                , double u0_inj,  double v0_inj,  double w0_inj
                                                                                , double uth_inj, double vth_inj, double wth_inj)
{

  long long counter=nop;
  double  FourPI =16*atan(1.0);

  double harvest;
  double prob, theta, sign, mu;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * fabs(rhoINJECT/(npcel_inj*FourPI)) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = ceil(npcel_inj*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                harvest =   rand()/(double)RAND_MAX;
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // Isotropic injection requires to generate the cosine of the azimutal anglee (=mu)
                // uniformly between -1 and 1 and then computing the sin of the azimuth form the
                // condition sin^2+cos^1=
                // Next the longitudinal angle is generated between 0 and 2 pi.

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = u0_inj + uth_inj*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = w0_inj + wth_inj*mu;


                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }

                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}
#else
/** Maxellian random velocity and uniform spatial injection */
int Particles3D::inject_mono_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center 
                                                                                , double u0_inj,  double v0_inj,  double w0_inj
                                                                                , double uth_inj, double vth_inj, double wth_inj)
{

  long long counter=nop;
  double  FourPI =16*atan(1.0);

  double harvest;
  double prob, theta, sign, mu;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx_inj; ii++)
          for (int jj=0; jj < npcely_inj; jj++)
            for (int kk=0; kk < npcelz_inj; kk++){
              x[counter] = (ii + .5)*(dx/npcelx_inj) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely_inj) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz_inj) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                harvest =   rand()/(double)RAND_MAX;
                // q = charg
                q[counter] =  (qom/fabs(qom))* rhoINJECT/(npcel_inj*FourPI) *(1.0/grid->getInvVOLc(i,j,k));
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // Isotropic injection requires to generate the cosine of the azimutal anglee (=mu)
                // uniformly between -1 and 1 and then computing the sin of the azimuth form the
                // condition sin^2+cos^1=
                // Next the longitudinal angle is generated between 0 and 2 pi.

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = u0_inj + uth_inj*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = w0_inj + wth_inj*mu;


                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
              //}
            }

  nop = counter;
  return nop;
}
#endif

#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial injection: all particles with the same charge */
int Particles3D::inject_mono_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col) {

  double L_square = col->getL_square_inj(ns);
  double x_center = col->getx_center_inj(ns);
  double y_center = col->gety_center_inj(ns);
  double z_center = col->getz_center_inj(ns);
  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);

  long long counter=nop;
  double  FourPI =16*atan(1.0);

  double harvest;
  double prob, theta, sign, mu;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * fabs(rhoINJECT/(npcel_inj*FourPI)) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = ceil(npcel_inj*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              double dstx = x[counter] - x_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                harvest =   rand()/(double)RAND_MAX;
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // Isotropic injection requires to generate the cosine of the azimutal anglee (=mu)
                // uniformly between -1 and 1 and then computing the sin of the azimuth form the
                // condition sin^2+cos^1=
                // Next the longitudinal angle is generated between 0 and 2 pi.

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = u0_inj + uth_inj*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = w0_inj + wth_inj*mu;


                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}
#else
/** Maxellian random velocity and uniform spatial injection */
int Particles3D::inject_mono_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col) {

  double L_square = col->getL_square_inj(ns);
  double x_center = col->getx_center_inj(ns);
  double y_center = col->gety_center_inj(ns);
  double z_center = col->getz_center_inj(ns);
  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);

  long long counter=nop;
  double  FourPI =16*atan(1.0);

  double harvest;
  double prob, theta, sign, mu;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx_inj; ii++)
          for (int jj=0; jj < npcely_inj; jj++)
            for (int kk=0; kk < npcelz_inj; kk++){
              x[counter] = (ii + .5)*(dx/npcelx_inj) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely_inj) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz_inj) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                if (ndim == 1) {
                   z[counter] = 0; y[counter] = 0;
                } else if (ndim == 2) {
                   z[counter] = 0;
                }
                harvest =   rand()/(double)RAND_MAX;
                // q = charg
                q[counter] =  (qom/fabs(qom))* (rhoINJECT/(FourPI*npcel_inj)) *(1.0/grid->getInvVOLc(i,j,k));
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;
                // Isotropic injection requires to generate the cosine of the azimutal anglee (=mu)
                // uniformly between -1 and 1 and then computing the sin of the azimuth form the
                // condition sin^2+cos^1=
                // Next the longitudinal angle is generated between 0 and 2 pi.

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = u0_inj + uth_inj*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = v0_inj + vth_inj*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = w0_inj + wth_inj*mu;


                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
              //}
            }

  nop = counter;
  return nop;
}
#endif


#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial distribution: All paticles with the same charge (weight) */
int Particles3D::monoenergetic_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

/* initialize random generator with different seed on different processor */
 
  double harvest;
  double prob, theta, sign, mu;
  long long counter=0;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = ceil(npcel*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);  
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = multiple*u0 + uth*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = multiple*w0 + wth*mu;

                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}
#else
/** Maxellian random velocity and uniform spatial distribution */
int Particles3D::monoenergetic_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

/* initialize random generator with different seed on different processor */
 
  double harvest;
  double prob, theta, sign, mu;
  long long counter=0;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              x[counter] = (ii + .5)*(dx/npcelx) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst;
              if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
              else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  (qom/fabs(qom))*(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = multiple*u0 + uth*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = multiple*w0 + wth*mu;

                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }

                counter++ ;
              }
            }

  nop = counter;
  return nop;
}
#endif

#ifdef _WITH_SAME_CHARGE_
/** Maxellian random velocity and uniform spatial distribution: All paticles with the same charge (weight) */
int Particles3D::monoenergetic_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

/* initialize random generator with different seed on different processor */
 
  double harvest;
  double prob, theta, sign, mu;
  long long counter=0;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {
          double Qref = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * volref;
          double vol = 1./grid->getInvVOLc(i,j,k);
          double facV = vol/volref;
          int npl = ceil(npcel*facV);

        for (int ii = 0; ii < npl; ii++) {
              x[counter] = drand48() * dx  + grid->getXN(i, j, k);  
              y[counter] = drand48() * dy  + grid->getYN(i, j, k);
              z[counter] = drand48() * dz  + grid->getZN(i, j, k);
              double dstx = x[counter] - x_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  Qref;
                if (ii == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = multiple*u0 + uth*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = multiple*w0 + wth*mu;

                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }


                counter++ ;
              }
            }
      }

  nop = counter;
  return nop;
}
#else
/** Maxellian random velocity and uniform spatial distribution */
int Particles3D::monoenergetic_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple){

/* initialize random generator with different seed on different processor */
 
  double harvest;
  double prob, theta, sign, mu;
  long long counter=0;
  for (int i=1; i< grid->getNXC()-1;i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              x[counter] = (ii + .5)*(dx/npcelx) + grid->getXN(i,j,k);   // x[i] = xstart + (xend-xstart)/2.0 + harvest1*((xend-xstart)/4.0)*cos(harvest2*2.0*M_PI);
              y[counter] = (jj + .5)*(dy/npcely) + grid->getYN(i,j,k);
              z[counter] = (kk + .5)*(dz/npcelz) + grid->getZN(i,j,k);
              double dstx = x[counter] - x_center;
              double dsty = y[counter] - y_center;
              double dstz = z[counter] - z_center;
              double dst = sqrt(dstx*dstx + dstz*dstz);
              if (dst < L_square/2) {
                // q = charg
                q[counter] =  (qom/fabs(qom))*(EMf->getRHOcs(i,j,k,ns)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                if (ii == 0 && jj == 0 && kk == 0 && i == 1 && j == 1 && k == 1)
                  cout << "Q at ("<< i<<","<<j<<","<<k<<") = "<<q[counter]<<endl;

                harvest =   rand()/(double)RAND_MAX;
                mu= harvest*2.0-1.0;

                harvest =   rand()/(double)RAND_MAX;
                theta = 2.0*M_PI*harvest;

                // u
                u[counter] = multiple*u0 + uth*sqrt(1.0-mu*mu)*cos(theta);
                // v
                v[counter] = multiple*v0 + vth*sqrt(1.0-mu*mu)*sin(theta);
                // w
                w[counter] = multiple*w0 + wth*mu;

                if (TrackParticleID) {
                  partID[counter]   = npTracked;
                  partRank[counter] = rank;
                  npTracked++;
                }

                counter++ ;
              }
            }

  nop = counter;
  return nop;
}
#endif




double Particles3D::ReturnToCenterCircle(double L_outer){
  // calculate accumulated charge on the spacecraft
  long long np_current = 0, nplast = nop-1;
  double r;
  double udotr;
  double ukick = 3.0 *uth;

  double xC = (Cylindrical == 1 ? 0 : Lx/2);
  double yC = Ly/2;
  double zC = Lz/2;

  while (np_current < nplast+1) {
    double xp = x[np_current]-xC;
    double yp = y[np_current]-yC;
    double zp = z[np_current]-zC;
    r = 1e-10 + sqrt(xp*xp + yp*yp + zp*zp);
    if (r> L_outer) {
      u[np_current] = -ukick * (x[np_current]-xC)/r;
      v[np_current] = -ukick * (y[np_current]-yC)/r;
      w[np_current] = -ukick * (z[np_current]-zC)/r;
      x[np_current] += u[np_current]*dt ;
      y[np_current] += v[np_current]*dt ;
      z[np_current] += w[np_current]*dt ;
      

      np_current++;
    } else {
      np_current++;
    }
  }
  nop = nplast +1;
  return(0.0);
}

void Particles3D::MaxwellianFromFieldFile(Grid* grid,Field* EMf,VirtualTopology3D* vct){

    long long seed = (rank + 1)*20 + ns;
    srand(seed);
    srand48(seed);

  if (vct->getCartesian_rank() == 0) {
    cout << "PARTICLES INITIALIZED FROM FIELDS WITH MAXWELLIAN DISTRIBUTION" << endl;
  }
  /*cout << "Maxwellian From Field File" << endl;*/
  double harvest;
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {

        AssignParticleFluid(seed,counter,i,j,k,grid,EMf);
      }
  nop = counter;
}

void Particles3D::MaxwellianFromFieldFileSymmetry(Grid* grid,Field* EMf,VirtualTopology3D* vct){

    long long seed = (rank + 1)*20 + ns;
    srand(seed);
    srand48(seed);

  if (vct->getCartesian_rank() == 0) {
    cout << "PARTICLES INITIALIZED FROM FIELDS WITH SYMMETRIC MAXWELLIAN DISTRIBUTION" << endl;
  }
  /*cout << "Maxwellian From Field File" << endl;*/
  double harvest;
  double prob, theta, sign;
  long long counter = 0;
  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int k = 1; k < grid->getNZC() - 1; k++) {

        AssignParticleFluidSymmetry(seed,counter,i,j,k,grid,EMf);
      }
  nop = counter;
}

void Particles3D::empty(Grid* grid,Field* EMf,VirtualTopology3D* vct){
        nop = 0;
}

/* Fix the charge of each particles by using the mass matrices */
void Particles3D::fixCharge(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective *col){

  computeMassMatrices(EMf, grid, vct);
  EMf->communicateGhostP2G(vct);
  EMf->computeRhotilde(vct, col, grid, ns);

  double ***rhotilde = EMf->getRhotilde(ns); 
  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz;
  for (int ip=0; ip<nop; ip++) {
    const double ixd = floor((x[ip] - xstart) * inv_dx);
    const double iyd = floor((y[ip] - ystart) * inv_dy);
    const double izd = floor((z[ip] - zstart) * inv_dz);
    int ix = 2 + int (ixd);
    int iy = 2 + int (iyd);
    int iz = 2 + int (izd);
    double xi[2], eta[2], zeta[2];
    xi  [0] = x[ip] - grid->getXN(ix-1,iy  ,iz  );
    eta [0] = y[ip] - grid->getYN(ix  ,iy-1,iz  );
    zeta[0] = z[ip] - grid->getZN(ix  ,iy  ,iz-1);
    xi  [1] = grid->getXN(ix,iy,iz) - x[ip];
    eta [1] = grid->getYN(ix,iy,iz) - y[ip];
    zeta[1] = grid->getZN(ix,iy,iz) - z[ip];

    double qp = 0.0;
    const double weight000 = xi[0] * eta[0] * zeta[0] * invVOL;
    const double weight001 = xi[0] * eta[0] * zeta[1] * invVOL;
    const double weight010 = xi[0] * eta[1] * zeta[0] * invVOL;
    const double weight011 = xi[0] * eta[1] * zeta[1] * invVOL;
    const double weight100 = xi[1] * eta[0] * zeta[0] * invVOL;
    const double weight101 = xi[1] * eta[0] * zeta[1] * invVOL;
    const double weight110 = xi[1] * eta[1] * zeta[0] * invVOL;
    const double weight111 = xi[1] * eta[1] * zeta[1] * invVOL;
    // 
    qp += weight000 *(rhotilde[ix][iy][iz]            )/grid->getInvVOLn(ix, iy, iz);
    qp += weight001 *(rhotilde[ix][iy][iz - 1]        )/grid->getInvVOLn(ix, iy, iz-1);
    qp += weight010 *(rhotilde[ix][iy - 1][iz]        )/grid->getInvVOLn(ix, iy-1, iz);
    qp += weight011 *(rhotilde[ix][iy - 1][iz - 1]    )/grid->getInvVOLn(ix, iy-1, iz-1);
    qp += weight100 *(rhotilde[ix - 1][iy][iz]        )/grid->getInvVOLn(ix-1, iy, iz);
    qp += weight101 *(rhotilde[ix - 1][iy][iz - 1]    )/grid->getInvVOLn(ix-1, iy, iz-1);
    qp += weight110 *(rhotilde[ix - 1][iy - 1][iz]    )/grid->getInvVOLn(ix-1, iy-1, iz);
    qp += weight111 *(rhotilde[ix - 1][iy - 1][iz - 1])/grid->getInvVOLn(ix-1, iy-1, iz-1);
  
    q[ip] = qp;
  }
}

void Particles3D::get_weights(Grid * grid, double xp, double yp, double zp, int& ix, int& iy, int& iz, double weights[2][2][2]){

  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz;
  const double ixd = floor((xp - xstart) * inv_dx);
  const double iyd = floor((yp - ystart) * inv_dy);
  const double izd = floor((zp - zstart) * inv_dz);

  ix = 2 + int (ixd);
  iy = 2 + int (iyd);
  iz = 2 + int (izd);

  if (ix < 1)
    ix = 1;
  if (iy < 1)
    iy = 1;
  if (iz < 1)
    iz = 1;
  if (ix > nxn - 1)
    ix = nxn - 1;
  if (iy > nyn - 1)
    iy = nyn - 1;
  if (iz > nzn - 1)
    iz = nzn - 1;

  double xi  [2];
  double eta [2];
  double zeta[2];

  xi  [0] = xp - grid->getXN(ix-1,iy  ,iz  );
  eta [0] = yp - grid->getYN(ix  ,iy-1,iz  );
  zeta[0] = zp - grid->getZN(ix  ,iy  ,iz-1);
  xi  [1] = grid->getXN(ix,iy,iz) - xp;
  eta [1] = grid->getYN(ix,iy,iz) - yp;
  zeta[1] = grid->getZN(ix,iy,iz) - zp;

  for (int ii = 0; ii < 2; ii++)
    for (int jj = 0; jj < 2; jj++)
      for (int kk = 0; kk < 2; kk++)
        weights[ii][jj][kk] = xi[ii] * eta[jj] * zeta[kk] * invVOL;
}

void Particles3D::get_El(const double weights[2][2][2], int ix, int iy, int iz, double& Exl, double& Eyl, double& Ezl, double*** Ex, double*** Ey, double*** Ez){

  Exl = 0.0;
  Eyl = 0.0;
  Ezl = 0.0;

  int l = 0;
  for (int i=0; i<=1; i++)
    for (int j=0; j<=1; j++)
      for (int k=0; k<=1; k++) {
        Exl += weights[i][j][k] * Ex[ix-i][iy-j][iz-k];
        Eyl += weights[i][j][k] * Ey[ix-i][iy-j][iz-k];
        Ezl += weights[i][j][k] * Ez[ix-i][iy-j][iz-k];
        l = l + 1;
      }

}

void Particles3D::get_Bl(const double weights[2][2][2], int ix, int iy, int iz, double& Bxl, double& Byl, double& Bzl, double*** Bx, double*** By, double*** Bz, double*** Bx_ext, double*** By_ext, double*** Bz_ext, double Fext){

  Bxl = 0.0;
  Byl = 0.0;
  Bzl = 0.0;

  int l = 0;
  for (int i=0; i<=1; i++)
    for (int j=0; j<=1; j++)
      for (int k=0; k<=1; k++) {
        Bxl += weights[i][j][k] * (Bx[ix-i][iy-j][iz-k] + Fext*Bx_ext[ix-i][iy-j][iz-k]);
        Byl += weights[i][j][k] * (By[ix-i][iy-j][iz-k] + Fext*By_ext[ix-i][iy-j][iz-k]);
        Bzl += weights[i][j][k] * (Bz[ix-i][iy-j][iz-k] + Fext*Bz_ext[ix-i][iy-j][iz-k]);
        l = l + 1;
      }
}

// Particles mover for the ECIMM algorithm
int Particles3D::updateVelocity(Collective * col, Grid * grid, VirtualTopology3D * vct, Field * EMf) {
  
  long np_fast = 0;
  if (vct->getCartesian_rank() == 0) {
    cout << "*** ECSIM MOVER species " << ns << endl;
    //cout << "*** ECSIM MOVER species " << ns << "( " << nop << " part ) ***"<< endl;
  }
  double start_mover_PC = MPI_Wtime();
  double ***Exth= asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getExth());
  double ***Eyth= asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEyth());
  double ***Ezth= asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEzth());
  double ***Ex_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEx_ext());
  double ***Ey_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEy_ext());
  double ***Ez_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEz_ext());
  double ***Bx = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx());
  double ***By = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy());
  double ***Bz = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz());
  double ***Bx_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx_ext());
  double ***By_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy_ext());
  double ***Bz_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz_ext());

//  double ***Fpextx, ***Fpexty, ***Fpextz;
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

  double Fext = EMf->getFext();
  if(Gravity)
    Fext /= qom;

  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz;
  // don't bother trying to push any particles simultaneously;
  // MIC already does vectorization automatically, and trying
  // to do it by hand only hurts performance.
#pragma omp parallel for
#pragma simd                    // this just slows things down (why?)
  for (long long rest = 0; rest < nop; rest++) {
    // Copy the velocities
    double up = u[rest];
    double vp = v[rest];
    double wp = w[rest];

    // copy the positions
    double xp = x[rest];
    double yp = y[rest];
    double zp = z[rest];
    double uptilde;
    double vptilde;
    double wptilde;
    const double ixd = floor((xp - xstart) * inv_dx);
    const double iyd = floor((yp - ystart) * inv_dy);
    const double izd = floor((zp - zstart) * inv_dz);
    int ix = 2 + int (ixd);
    int iy = 2 + int (iyd);
    int iz = 2 + int (izd);
    double xi[2], eta[2], zeta[2];
    xi  [0] = xp - grid->getXN(ix-1,iy  ,iz  );
    eta [0] = yp - grid->getYN(ix  ,iy-1,iz  );
    zeta[0] = zp - grid->getZN(ix  ,iy  ,iz-1);
    xi  [1] = grid->getXN(ix,iy,iz) - xp;
    eta [1] = grid->getYN(ix,iy,iz) - yp;
    zeta[1] = grid->getZN(ix,iy,iz) - zp;

    double Exl = 0.0;
    double Eyl = 0.0;
    double Ezl = 0.0;
    double Bxl = 0.0;
    double Byl = 0.0;
    double Bzl = 0.0;
    double Fxl = 0.0;
    double Fyl = 0.0;
    double Fzl = 0.0;

    // MIC refuses to vectorize this ...
    // 
    // double weight[2][2][2];
    // for (int ii = 0; ii < 2; ii++)
    // for (int jj = 0; jj < 2; jj++)
    // for (int kk = 0; kk < 2; kk++)
    // weight[ii][jj][kk] = xi[ii] * eta[jj] * zeta[kk] * invVOL;
    // for (int ii = 0; ii < 2; ii++)
    // for (int jj = 0; jj < 2; jj++)
    // for (int kk = 0; kk < 2; kk++) {
    // const double Exlp = weight[ii][jj][kk] * Ex.get(ix - ii, iy - jj, iz - kk);
    // const double Eylp = weight[ii][jj][kk] * Ey.get(ix - ii, iy - jj, iz - kk);
    // const double Ezlp = weight[ii][jj][kk] * Ez.get(ix - ii, iy - jj, iz - kk);
    // const double Bxlp = weight[ii][jj][kk] * Bx.get(ix - ii, iy - jj, iz - kk);
    // const double Bylp = weight[ii][jj][kk] * By.get(ix - ii, iy - jj, iz - kk);
    // const double Bzlp = weight[ii][jj][kk] * Bz.get(ix - ii, iy - jj, iz - kk);
    // Exl += Exlp;
    // Eyl += Eylp;
    // Ezl += Ezlp;
    // Bxl += Bxlp;
    // Byl += Bylp;
    // Bzl += Bzlp;
    // }

    // ... so we expand things out instead
    // 
    const double weight000 = xi[0] * eta[0] * zeta[0] * invVOL;
    const double weight001 = xi[0] * eta[0] * zeta[1] * invVOL;
    const double weight010 = xi[0] * eta[1] * zeta[0] * invVOL;
    const double weight011 = xi[0] * eta[1] * zeta[1] * invVOL;
    const double weight100 = xi[1] * eta[0] * zeta[0] * invVOL;
    const double weight101 = xi[1] * eta[0] * zeta[1] * invVOL;
    const double weight110 = xi[1] * eta[1] * zeta[0] * invVOL;
    const double weight111 = xi[1] * eta[1] * zeta[1] * invVOL;
    // 
    Bxl += weight000 * (Bx[ix][iy][iz]             + Fext*Bx_ext[ix][iy][iz]);
    Bxl += weight001 * (Bx[ix][iy][iz - 1]         + Fext*Bx_ext[ix][iy][iz-1]);
    Bxl += weight010 * (Bx[ix][iy - 1][iz]         + Fext*Bx_ext[ix][iy-1][iz]);
    Bxl += weight011 * (Bx[ix][iy - 1][iz - 1]     + Fext*Bx_ext[ix][iy-1][iz-1]);
    Bxl += weight100 * (Bx[ix - 1][iy][iz]         + Fext*Bx_ext[ix-1][iy][iz]);
    Bxl += weight101 * (Bx[ix - 1][iy][iz - 1]     + Fext*Bx_ext[ix-1][iy][iz-1]);
    Bxl += weight110 * (Bx[ix - 1][iy - 1][iz]     + Fext*Bx_ext[ix-1][iy-1][iz]);
    Bxl += weight111 * (Bx[ix - 1][iy - 1][iz - 1] + Fext*Bx_ext[ix-1][iy-1][iz-1]);
    // 
    Byl += weight000 * (By[ix][iy][iz]             + Fext*By_ext[ix][iy][iz]);
    Byl += weight001 * (By[ix][iy][iz - 1]         + Fext*By_ext[ix][iy][iz-1]);
    Byl += weight010 * (By[ix][iy - 1][iz]         + Fext*By_ext[ix][iy-1][iz]);
    Byl += weight011 * (By[ix][iy - 1][iz - 1]     + Fext*By_ext[ix][iy-1][iz-1]);
    Byl += weight100 * (By[ix - 1][iy][iz]         + Fext*By_ext[ix-1][iy][iz]);
    Byl += weight101 * (By[ix - 1][iy][iz - 1]     + Fext*By_ext[ix-1][iy][iz-1]);
    Byl += weight110 * (By[ix - 1][iy - 1][iz]     + Fext*By_ext[ix-1][iy-1][iz]);
    Byl += weight111 * (By[ix - 1][iy - 1][iz - 1] + Fext*By_ext[ix-1][iy-1][iz-1]);
    // 
    Bzl += weight000 * (Bz[ix][iy][iz]             + Fext*Bz_ext[ix][iy][iz]);
    Bzl += weight001 * (Bz[ix][iy][iz - 1]         + Fext*Bz_ext[ix][iy][iz-1]);
    Bzl += weight010 * (Bz[ix][iy - 1][iz]         + Fext*Bz_ext[ix][iy-1][iz]);
    Bzl += weight011 * (Bz[ix][iy - 1][iz - 1]     + Fext*Bz_ext[ix][iy-1][iz-1]);
    Bzl += weight100 * (Bz[ix - 1][iy][iz]         + Fext*Bz_ext[ix-1][iy][iz]);
    Bzl += weight101 * (Bz[ix - 1][iy][iz - 1]     + Fext*Bz_ext[ix-1][iy][iz-1]);
    Bzl += weight110 * (Bz[ix - 1][iy - 1][iz]     + Fext*Bz_ext[ix-1][iy-1][iz]);
    Bzl += weight111 * (Bz[ix - 1][iy - 1][iz - 1] + Fext*Bz_ext[ix-1][iy-1][iz-1]);
    // 
    Exl += weight000 * (Exth[ix][iy][iz]             + Fext*Ex_ext[ix][iy][iz]);
    Exl += weight001 * (Exth[ix][iy][iz - 1]         + Fext*Ex_ext[ix][iy][iz - 1]);
    Exl += weight010 * (Exth[ix][iy - 1][iz]         + Fext*Ex_ext[ix][iy - 1][iz]);
    Exl += weight011 * (Exth[ix][iy - 1][iz - 1]     + Fext*Ex_ext[ix][iy - 1][iz - 1]);
    Exl += weight100 * (Exth[ix - 1][iy][iz]         + Fext*Ex_ext[ix - 1][iy][iz]);
    Exl += weight101 * (Exth[ix - 1][iy][iz - 1]     + Fext*Ex_ext[ix - 1][iy][iz - 1]);
    Exl += weight110 * (Exth[ix - 1][iy - 1][iz]     + Fext*Ex_ext[ix - 1][iy - 1][iz]);
    Exl += weight111 * (Exth[ix - 1][iy - 1][iz - 1] + Fext*Ex_ext[ix - 1][iy - 1][iz - 1]);
    //                                                                                    
    Eyl += weight000 * (Eyth[ix][iy][iz]             + Fext*Ey_ext[ix][iy][iz]);
    Eyl += weight001 * (Eyth[ix][iy][iz - 1]         + Fext*Ey_ext[ix][iy][iz - 1]);
    Eyl += weight010 * (Eyth[ix][iy - 1][iz]         + Fext*Ey_ext[ix][iy - 1][iz]);
    Eyl += weight011 * (Eyth[ix][iy - 1][iz - 1]     + Fext*Ey_ext[ix][iy - 1][iz - 1]);
    Eyl += weight100 * (Eyth[ix - 1][iy][iz]         + Fext*Ey_ext[ix - 1][iy][iz]);
    Eyl += weight101 * (Eyth[ix - 1][iy][iz - 1]     + Fext*Ey_ext[ix - 1][iy][iz - 1]);
    Eyl += weight110 * (Eyth[ix - 1][iy - 1][iz]     + Fext*Ey_ext[ix - 1][iy - 1][iz]);
    Eyl += weight111 * (Eyth[ix - 1][iy - 1][iz - 1] + Fext*Ey_ext[ix - 1][iy - 1][iz - 1]);
    //                                                                                    
    Ezl += weight000 * (Ezth[ix][iy][iz]             + Fext*Ez_ext[ix][iy][iz]);
    Ezl += weight001 * (Ezth[ix][iy][iz - 1]         + Fext*Ez_ext[ix][iy][iz - 1]);
    Ezl += weight010 * (Ezth[ix][iy - 1][iz]         + Fext*Ez_ext[ix][iy - 1][iz]);
    Ezl += weight011 * (Ezth[ix][iy - 1][iz - 1]     + Fext*Ez_ext[ix][iy - 1][iz - 1]);
    Ezl += weight100 * (Ezth[ix - 1][iy][iz]         + Fext*Ez_ext[ix - 1][iy][iz]);
    Ezl += weight101 * (Ezth[ix - 1][iy][iz - 1]     + Fext*Ez_ext[ix - 1][iy][iz - 1]);
    Ezl += weight110 * (Ezth[ix - 1][iy - 1][iz]     + Fext*Ez_ext[ix - 1][iy - 1][iz]);
    Ezl += weight111 * (Ezth[ix - 1][iy - 1][iz - 1] + Fext*Ez_ext[ix - 1][iy - 1][iz - 1]);

    if (EMf->getParticleExternalForce()) {
//      Fxl += weight000 * Fpextx[ix][iy][iz]            ; 
//      Fxl += weight001 * Fpextx[ix][iy][iz - 1]        ; 
//      Fxl += weight010 * Fpextx[ix][iy - 1][iz]        ; 
//      Fxl += weight011 * Fpextx[ix][iy - 1][iz - 1]    ; 
//      Fxl += weight100 * Fpextx[ix - 1][iy][iz]        ; 
//      Fxl += weight101 * Fpextx[ix - 1][iy][iz - 1]    ; 
//      Fxl += weight110 * Fpextx[ix - 1][iy - 1][iz]    ; 
//      Fxl += weight111 * Fpextx[ix - 1][iy - 1][iz - 1]; 
//      //
//      Fyl += weight000 * Fpexty[ix][iy][iz]            ; 
//      Fyl += weight001 * Fpexty[ix][iy][iz - 1]        ; 
//      Fyl += weight010 * Fpexty[ix][iy - 1][iz]        ; 
//      Fyl += weight011 * Fpexty[ix][iy - 1][iz - 1]    ; 
//      Fyl += weight100 * Fpexty[ix - 1][iy][iz]        ; 
//      Fyl += weight101 * Fpexty[ix - 1][iy][iz - 1]    ; 
//      Fyl += weight110 * Fpexty[ix - 1][iy - 1][iz]    ; 
//      Fyl += weight111 * Fpexty[ix - 1][iy - 1][iz - 1]; 
//      //
//      Fzl += weight000 * Fpextz[ix][iy][iz]            ; 
//      Fzl += weight001 * Fpextz[ix][iy][iz - 1]        ; 
//      Fzl += weight010 * Fpextz[ix][iy - 1][iz]        ; 
//      Fzl += weight011 * Fpextz[ix][iy - 1][iz - 1]    ; 
//      Fzl += weight100 * Fpextz[ix - 1][iy][iz]        ; 
//      Fzl += weight101 * Fpextz[ix - 1][iy][iz - 1]    ; 
//      Fzl += weight110 * Fpextz[ix - 1][iy - 1][iz]    ; 
//      Fzl += weight111 * Fpextz[ix - 1][iy - 1][iz - 1]; 

      // Initialize complex acceleration
      for (int nn=0; nn<3; nn++) ac[nn] = std::complex<double>(0.0, 0.0);
      // Compute complex acc from aaFourier
      for (int nn=0; nn<3; nn++)
        for (int mm=0; mm<6; mm++) {
          double kdotx = kk[mm][0]*xp + kk[mm][1]*yp + kk[mm][2]*zp;        
          ac[nn] += aaF[mm][nn]*(std::complex<double>(std::cos(kdotx), std::sin(kdotx)));
        }
      // Store real acceleration
      Fxl = std::real(ac[0]);
      Fyl = std::real(ac[1]);
      Fzl = std::real(ac[2]);
    }

    if (testpart) {
      partEx[rest] = Exl;
      partEy[rest] = Eyl;
      partEz[rest] = Ezl;
      partBx[rest] = Bxl;
      partBy[rest] = Byl;
      partBz[rest] = Bzl;
    }

    // 
    // End of interpolation

    double beta = 0.5*qom*dt;
    
    double vbEx = up + beta*Exl + 0.5*dt*Fxl;
    double vbEy = vp + beta*Eyl + 0.5*dt*Fyl;
    double vbEz = wp + beta*Ezl + 0.5*dt*Fzl;

    // V tilde = alpha*(v + beta*E)
    // GL Jun3, 2023 division by c added
    double omcx = beta * Bxl/c;
    double omcy = beta * Byl/c;
    double omcz = beta * Bzl/c;
    double denom = 1.0 / (1.0 + omcx * omcx + omcy * omcy + omcz * omcz);
    double edotb = vbEx * omcx + vbEy * omcy + vbEz * omcz;
    uptilde = (vbEx + (vbEy * omcz - vbEz * omcy + edotb * omcx)) * denom;
    vptilde = (vbEy + (vbEz * omcx - vbEx * omcz + edotb * omcy)) * denom;
    wptilde = (vbEz + (vbEx * omcy - vbEy * omcx + edotb * omcz)) * denom;


    // update the velocity
    up = 2.0 * uptilde - u[rest];
    vp = 2.0 * vptilde - v[rest];
    wp = 2.0 * wptilde - w[rest];

    #ifdef __JDOTE_TEST__
    ubar[rest] = uptilde;
    vbar[rest] = vptilde;
    wbar[rest] = wptilde;
    #endif

    mirror(vct, xp, yp, zp, up, vp, wp,Bxl, Byl, Bzl);

    u[rest] = up;
    v[rest] = vp;
    w[rest] = wp;

    if (CFL_Particle) {
      // Control: particles are not allowed to have velocities larger than 
      // dx/dt
      double FAC = 0.4;
      if (u[rest] > dx/dt) {
        np_fast++;
        u[rest] = FAC*dx/dt;
      }
      else if (u[rest] < -dx/dt) {
        np_fast++;
        u[rest] = -FAC*dx/dt;
      }
      if (v[rest] > dy/dt) {
        np_fast++;
        v[rest] = FAC*dy/dt;
      }
      else if (v[rest] < -dy/dt) {
        np_fast++;
        v[rest] = -FAC*dy/dt;
      }
      if (grid->getNZN() > 3) {
        if (w[rest] > dz/dt) {
          np_fast++;
          w[rest] = FAC*dz/dt;
        }
        else if (w[rest] < -dz/dt) {
          np_fast++;
          w[rest] = -FAC*dz/dt;
        }
      }
    }

    if (EMf->getParticleExternalForce()) {
      double vv = sqrt(up*up+vp*vp+wp*wp);
      if (vv > 0.7) {
        u[rest] = u[rest]*0.7/vv;
        v[rest] = v[rest]*0.7/vv;
        w[rest] = w[rest]*0.7/vv;
      }
    }
  }

//  if (np_fast > 0) printf("WARNING: %d particles in proc %d had a very large velocity. They have been fixed\n", np_fast, rank);

  return (0);                   // exit succcesfully (hopefully) 
}

// Particles mover for the relativistic ECIMM algorithm
int Particles3D::updateVelocity_rel(Collective * col, Grid * grid, VirtualTopology3D * vct, Field * EMf) {
  
  long np_fast = 0;
  if (vct->getCartesian_rank() == 0) {
    cout << "*** ECSIM RELATIVISTIC MOVER species " << ns << endl;
    //cout << "*** ECSIM MOVER species " << ns << "( " << nop << " part ) ***"<< endl;
  }
  double start_mover_PC = MPI_Wtime();
  double ***Exth= asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getExth());
  double ***Eyth= asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEyth());
  double ***Ezth= asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEzth());
  double ***Ex_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEx_ext());
  double ***Ey_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEy_ext());
  double ***Ez_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEz_ext());
  double ***Bx = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx());
  double ***By = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy());
  double ***Bz = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz());
  double ***Bx_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx_ext());
  double ***By_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy_ext());
  double ***Bz_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz_ext());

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

  double Fext = EMf->getFext();
  if(Gravity)
    Fext /= qom;

  const double qomdt2 = qom*dt*0.5;

  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz;
  // don't bother trying to push any particles simultaneously;
  // MIC already does vectorization automatically, and trying
  // to do it by hand only hurts performance.
#pragma omp parallel for
#pragma simd                    // this just slows things down (why?)
  for (long long rest = 0; rest < nop; rest++) {
    // Store old quantities
    double xp = x[rest];
    double yp = y[rest];
    double zp = z[rest];
    double up = u[rest];
    double vp = v[rest];
    double wp = w[rest];
    double gp = sqrt(1.+(up*up+vp*vp+wp*wp)/c/c);
    const double upold = up;
    const double vpold = vp;
    const double wpold = wp;
    const double gpold = gp;
    double uxbar, uybar, uzbar, gbar;

    // interpolation G-->P
    const double ixd = floor((xp - xstart) * inv_dx);
    const double iyd = floor((yp - ystart) * inv_dy);
    const double izd = floor((zp - zstart) * inv_dz);
    int ix = 2 + int (ixd);
    int iy = 2 + int (iyd);
    int iz = 2 + int (izd);
    double xi[2], eta[2], zeta[2];
    xi  [0] = xp - grid->getXN(ix-1,iy  ,iz  );
    eta [0] = yp - grid->getYN(ix  ,iy-1,iz  );
    zeta[0] = zp - grid->getZN(ix  ,iy  ,iz-1);
    xi  [1] = grid->getXN(ix,iy,iz) - xp;
    eta [1] = grid->getYN(ix,iy,iz) - yp;
    zeta[1] = grid->getZN(ix,iy,iz) - zp;

    double Exl = 0.0;
    double Eyl = 0.0;
    double Ezl = 0.0;
    double Bxl = 0.0;
    double Byl = 0.0;
    double Bzl = 0.0;
    double Fxl = 0.0;
    double Fyl = 0.0;
    double Fzl = 0.0;

    // MIC refuses to vectorize this ...
    // 
    // double weight[2][2][2];
    // for (int ii = 0; ii < 2; ii++)
    // for (int jj = 0; jj < 2; jj++)
    // for (int kk = 0; kk < 2; kk++)
    // weight[ii][jj][kk] = xi[ii] * eta[jj] * zeta[kk] * invVOL;
    // for (int ii = 0; ii < 2; ii++)
    // for (int jj = 0; jj < 2; jj++)
    // for (int kk = 0; kk < 2; kk++) {
    // const double Exlp = weight[ii][jj][kk] * Ex.get(ix - ii, iy - jj, iz - kk);
    // const double Eylp = weight[ii][jj][kk] * Ey.get(ix - ii, iy - jj, iz - kk);
    // const double Ezlp = weight[ii][jj][kk] * Ez.get(ix - ii, iy - jj, iz - kk);
    // const double Bxlp = weight[ii][jj][kk] * Bx.get(ix - ii, iy - jj, iz - kk);
    // const double Bylp = weight[ii][jj][kk] * By.get(ix - ii, iy - jj, iz - kk);
    // const double Bzlp = weight[ii][jj][kk] * Bz.get(ix - ii, iy - jj, iz - kk);
    // Exl += Exlp;
    // Eyl += Eylp;
    // Ezl += Ezlp;
    // Bxl += Bxlp;
    // Byl += Bylp;
    // Bzl += Bzlp;
    // }

    // ... so we expand things out instead
    // 
    const double weight000 = xi[0] * eta[0] * zeta[0] * invVOL;
    const double weight001 = xi[0] * eta[0] * zeta[1] * invVOL;
    const double weight010 = xi[0] * eta[1] * zeta[0] * invVOL;
    const double weight011 = xi[0] * eta[1] * zeta[1] * invVOL;
    const double weight100 = xi[1] * eta[0] * zeta[0] * invVOL;
    const double weight101 = xi[1] * eta[0] * zeta[1] * invVOL;
    const double weight110 = xi[1] * eta[1] * zeta[0] * invVOL;
    const double weight111 = xi[1] * eta[1] * zeta[1] * invVOL;
    // 
    Bxl += weight000 * (Bx[ix][iy][iz]             + Fext*Bx_ext[ix][iy][iz]);
    Bxl += weight001 * (Bx[ix][iy][iz - 1]         + Fext*Bx_ext[ix][iy][iz-1]);
    Bxl += weight010 * (Bx[ix][iy - 1][iz]         + Fext*Bx_ext[ix][iy-1][iz]);
    Bxl += weight011 * (Bx[ix][iy - 1][iz - 1]     + Fext*Bx_ext[ix][iy-1][iz-1]);
    Bxl += weight100 * (Bx[ix - 1][iy][iz]         + Fext*Bx_ext[ix-1][iy][iz]);
    Bxl += weight101 * (Bx[ix - 1][iy][iz - 1]     + Fext*Bx_ext[ix-1][iy][iz-1]);
    Bxl += weight110 * (Bx[ix - 1][iy - 1][iz]     + Fext*Bx_ext[ix-1][iy-1][iz]);
    Bxl += weight111 * (Bx[ix - 1][iy - 1][iz - 1] + Fext*Bx_ext[ix-1][iy-1][iz-1]);
    // 
    Byl += weight000 * (By[ix][iy][iz]             + Fext*By_ext[ix][iy][iz]);
    Byl += weight001 * (By[ix][iy][iz - 1]         + Fext*By_ext[ix][iy][iz-1]);
    Byl += weight010 * (By[ix][iy - 1][iz]         + Fext*By_ext[ix][iy-1][iz]);
    Byl += weight011 * (By[ix][iy - 1][iz - 1]     + Fext*By_ext[ix][iy-1][iz-1]);
    Byl += weight100 * (By[ix - 1][iy][iz]         + Fext*By_ext[ix-1][iy][iz]);
    Byl += weight101 * (By[ix - 1][iy][iz - 1]     + Fext*By_ext[ix-1][iy][iz-1]);
    Byl += weight110 * (By[ix - 1][iy - 1][iz]     + Fext*By_ext[ix-1][iy-1][iz]);
    Byl += weight111 * (By[ix - 1][iy - 1][iz - 1] + Fext*By_ext[ix-1][iy-1][iz-1]);
    // 
    Bzl += weight000 * (Bz[ix][iy][iz]             + Fext*Bz_ext[ix][iy][iz]);
    Bzl += weight001 * (Bz[ix][iy][iz - 1]         + Fext*Bz_ext[ix][iy][iz-1]);
    Bzl += weight010 * (Bz[ix][iy - 1][iz]         + Fext*Bz_ext[ix][iy-1][iz]);
    Bzl += weight011 * (Bz[ix][iy - 1][iz - 1]     + Fext*Bz_ext[ix][iy-1][iz-1]);
    Bzl += weight100 * (Bz[ix - 1][iy][iz]         + Fext*Bz_ext[ix-1][iy][iz]);
    Bzl += weight101 * (Bz[ix - 1][iy][iz - 1]     + Fext*Bz_ext[ix-1][iy][iz-1]);
    Bzl += weight110 * (Bz[ix - 1][iy - 1][iz]     + Fext*Bz_ext[ix-1][iy-1][iz]);
    Bzl += weight111 * (Bz[ix - 1][iy - 1][iz - 1] + Fext*Bz_ext[ix-1][iy-1][iz-1]);
    // 
    Exl += weight000 * (Exth[ix][iy][iz]             + Fext*Ex_ext[ix][iy][iz]);
    Exl += weight001 * (Exth[ix][iy][iz - 1]         + Fext*Ex_ext[ix][iy][iz - 1]);
    Exl += weight010 * (Exth[ix][iy - 1][iz]         + Fext*Ex_ext[ix][iy - 1][iz]);
    Exl += weight011 * (Exth[ix][iy - 1][iz - 1]     + Fext*Ex_ext[ix][iy - 1][iz - 1]);
    Exl += weight100 * (Exth[ix - 1][iy][iz]         + Fext*Ex_ext[ix - 1][iy][iz]);
    Exl += weight101 * (Exth[ix - 1][iy][iz - 1]     + Fext*Ex_ext[ix - 1][iy][iz - 1]);
    Exl += weight110 * (Exth[ix - 1][iy - 1][iz]     + Fext*Ex_ext[ix - 1][iy - 1][iz]);
    Exl += weight111 * (Exth[ix - 1][iy - 1][iz - 1] + Fext*Ex_ext[ix - 1][iy - 1][iz - 1]);
    //                                                                                    
    Eyl += weight000 * (Eyth[ix][iy][iz]             + Fext*Ey_ext[ix][iy][iz]);
    Eyl += weight001 * (Eyth[ix][iy][iz - 1]         + Fext*Ey_ext[ix][iy][iz - 1]);
    Eyl += weight010 * (Eyth[ix][iy - 1][iz]         + Fext*Ey_ext[ix][iy - 1][iz]);
    Eyl += weight011 * (Eyth[ix][iy - 1][iz - 1]     + Fext*Ey_ext[ix][iy - 1][iz - 1]);
    Eyl += weight100 * (Eyth[ix - 1][iy][iz]         + Fext*Ey_ext[ix - 1][iy][iz]);
    Eyl += weight101 * (Eyth[ix - 1][iy][iz - 1]     + Fext*Ey_ext[ix - 1][iy][iz - 1]);
    Eyl += weight110 * (Eyth[ix - 1][iy - 1][iz]     + Fext*Ey_ext[ix - 1][iy - 1][iz]);
    Eyl += weight111 * (Eyth[ix - 1][iy - 1][iz - 1] + Fext*Ey_ext[ix - 1][iy - 1][iz - 1]);
    //                                                                                    
    Ezl += weight000 * (Ezth[ix][iy][iz]             + Fext*Ez_ext[ix][iy][iz]);
    Ezl += weight001 * (Ezth[ix][iy][iz - 1]         + Fext*Ez_ext[ix][iy][iz - 1]);
    Ezl += weight010 * (Ezth[ix][iy - 1][iz]         + Fext*Ez_ext[ix][iy - 1][iz]);
    Ezl += weight011 * (Ezth[ix][iy - 1][iz - 1]     + Fext*Ez_ext[ix][iy - 1][iz - 1]);
    Ezl += weight100 * (Ezth[ix - 1][iy][iz]         + Fext*Ez_ext[ix - 1][iy][iz]);
    Ezl += weight101 * (Ezth[ix - 1][iy][iz - 1]     + Fext*Ez_ext[ix - 1][iy][iz - 1]);
    Ezl += weight110 * (Ezth[ix - 1][iy - 1][iz]     + Fext*Ez_ext[ix - 1][iy - 1][iz]);
    Ezl += weight111 * (Ezth[ix - 1][iy - 1][iz - 1] + Fext*Ez_ext[ix - 1][iy - 1][iz - 1]);
    if (EMf->getParticleExternalForce()) {
//      Fxl += weight000 * Fpextx[ix][iy][iz]            ; 
//      Fxl += weight001 * Fpextx[ix][iy][iz - 1]        ; 
//      Fxl += weight010 * Fpextx[ix][iy - 1][iz]        ; 
//      Fxl += weight011 * Fpextx[ix][iy - 1][iz - 1]    ; 
//      Fxl += weight100 * Fpextx[ix - 1][iy][iz]        ; 
//      Fxl += weight101 * Fpextx[ix - 1][iy][iz - 1]    ; 
//      Fxl += weight110 * Fpextx[ix - 1][iy - 1][iz]    ; 
//      Fxl += weight111 * Fpextx[ix - 1][iy - 1][iz - 1]; 
//      //
//      Fyl += weight000 * Fpexty[ix][iy][iz]            ; 
//      Fyl += weight001 * Fpexty[ix][iy][iz - 1]        ; 
//      Fyl += weight010 * Fpexty[ix][iy - 1][iz]        ; 
//      Fyl += weight011 * Fpexty[ix][iy - 1][iz - 1]    ; 
//      Fyl += weight100 * Fpexty[ix - 1][iy][iz]        ; 
//      Fyl += weight101 * Fpexty[ix - 1][iy][iz - 1]    ; 
//      Fyl += weight110 * Fpexty[ix - 1][iy - 1][iz]    ; 
//      Fyl += weight111 * Fpexty[ix - 1][iy - 1][iz - 1]; 
//      //
//      Fzl += weight000 * Fpextz[ix][iy][iz]            ; 
//      Fzl += weight001 * Fpextz[ix][iy][iz - 1]        ; 
//      Fzl += weight010 * Fpextz[ix][iy - 1][iz]        ; 
//      Fzl += weight011 * Fpextz[ix][iy - 1][iz - 1]    ; 
//      Fzl += weight100 * Fpextz[ix - 1][iy][iz]        ; 
//      Fzl += weight101 * Fpextz[ix - 1][iy][iz - 1]    ; 
//      Fzl += weight110 * Fpextz[ix - 1][iy - 1][iz]    ; 
//      Fzl += weight111 * Fpextz[ix - 1][iy - 1][iz - 1]; 

      // Initialize complex acceleration
      for (int nn=0; nn<3; nn++) ac[nn] = std::complex<double>(0.0, 0.0);
      // Compute complex acc from aaFourier
      for (int nn=0; nn<3; nn++)
        for (int mm=0; mm<6; mm++) {
          double kdotx = kk[mm][0]*xp + kk[mm][1]*yp + kk[mm][2]*zp;        
          ac[nn] += aaF[mm][nn]*(std::complex<double>(std::cos(kdotx), std::sin(kdotx)));
        }
      // Store real acceleration
      Fxl = std::real(ac[0]);
      Fyl = std::real(ac[1]);
      Fzl = std::real(ac[2]);
    }

    if (testpart) {
      partEx[rest] = Exl;
      partEy[rest] = Eyl;
      partEz[rest] = Ezl;
      partBx[rest] = Bxl;
      partBy[rest] = Byl;
      partBz[rest] = Bzl;
    }

    if (RelPusher == "Boris") {
      // Boris pusher:
      const double wx = u[rest] + qomdt2 * Exl + 0.5*dt * Fxl;
      const double wy = v[rest] + qomdt2 * Eyl + 0.5*dt * Fyl;
      const double wz = w[rest] + qomdt2 * Ezl + 0.5*dt * Fzl;
      double gamma = sqrt(1.0 + wx *wx + wy *wy + wz *wz);
      Bxl *=qomdt2 / gamma;
      Byl *=qomdt2 / gamma;
      Bzl *=qomdt2 / gamma;
      const double h2 = Bxl * Bxl + Byl * Byl + Bzl * Bzl;
      
      // solve the velocity equation (Relativistic Boris method)
      double uxnew = -(pow(Byl,2)*wx) - pow(Bzl,2)*wx + Bxl*Byl*wy +
                       Bzl*wy - Byl*wz + Bxl*Bzl*wz;
      double uynew = Bxl*Byl*wx - Bzl*wx - pow(Bxl,2)*wy -
                       pow(Bzl,2)*wy + Bxl*wz + Byl*Bzl*wz;
      double uznew = Byl*wx + Bxl*Bzl*wx - Bxl*wy + Byl*Bzl*wy -
                       pow(Bxl,2)*wz - pow(Byl,2)*wz;
      up = wx + uxnew *2.0/(1.0+h2) + qomdt2 * Exl + 0.5*dt * Fxl;
      vp = wy + uynew *2.0/(1.0+h2) + qomdt2 * Eyl + 0.5*dt * Fyl;
      wp = wz + uznew *2.0/(1.0+h2) + qomdt2 * Ezl + 0.5*dt * Fzl;
    }
    else if (RelPusher == "LapentaMarkidis") {
      // Lapenta-Markidis pusher:
      double epsx = qomdt2*Exl + 0.5*dt*Fxl;
      double epsy = qomdt2*Eyl + 0.5*dt*Fyl;
      double epsz = qomdt2*Ezl + 0.5*dt*Fzl;
      double betax = qomdt2*Bxl/c;
      double betay = qomdt2*Byl/c;
      double betaz = qomdt2*Bzl/c;
      double beta2 = betax*betax+betay*betay+betaz*betaz;
      double upx = upold + epsx;
      double upy = vpold + epsy;
      double upz = wpold + epsz;
  
      // Polynomial coefficients
      double updote = upx*epsx+upy*epsy+upz*epsz;
      double bdote = betax*epsx+betay*epsy+betaz*epsz;
      double updotb = upx*betax+upy*betay+upz*betaz;
      double upcrossb_x = (upy*betaz-upz*betay);
      double upcrossb_y = (-upx*betaz+upz*betax);
      double upcrossb_z = (upx*betay-upy*betax);
      double aa = updote - beta2;
      double bb = upcrossb_x*epsx+upcrossb_y*epsy+upcrossb_z*epsz+ gpold*beta2;
      double cc = updotb*bdote;
      
      // New way of solving (doesn't work?)
//      std::complex<double>* solutions = solve_quartic(gpold, aa, bb, cc);
//
//      gbar = 1.0;
//      for (int ic=0; ic<4; ic++) {
//        if (solutions[ic].imag()==0.0) gbar = max(gbar,solutions[ic].real());
//      }
//
//      delete[] solutions;

      // Old way of solving
      // Solution coefficients
      double AA = 2.*aa/3.+gpold*gpold/4.;
      double BB = 4.*aa*gpold+8.*bb+gpold*gpold*gpold;
      double DD = aa*aa-3.*bb*gpold-12.*cc;
      double FF = -2.*aa*aa*aa+9.*aa*bb*gpold-72.*aa*cc+27.*bb*bb-27.*cc*gpold*gpold;
      std::complex<double> GG = FF*FF-4.*DD*DD*DD;
      std::complex<double> EE;
      if (std::real((FF+sqrt(GG))/2.)<0.) EE = -pow(-(FF+sqrt(GG))/2.,1./3.);
      else EE = pow((FF+sqrt(GG))/2.,1./3.);
      std::complex<double> CC = DD/(EE+1.e-20)/3.+EE/3.;
      // Solution
      std::complex<double> gbarc = gpold/4.+sqrt(2.*AA+BB/4./sqrt(AA+CC+1.e-20)-CC)/2.+sqrt(AA+CC)/2.;
      gbar = (double) std::real(gbarc);
      
      uxbar = (upx+(upx*betax+upy*betay+upz*betaz)*betax/(gbar*gbar)+(upy*betaz-upz*betay)/gbar)/(1.+beta2/gbar/gbar);
      uybar = (upy+(upx*betax+upy*betay+upz*betaz)*betay/(gbar*gbar)+(-upx*betaz+upz*betax)/gbar)/(1.+beta2/gbar/gbar);
      uzbar = (upz+(upx*betax+upy*betay+upz*betaz)*betaz/(gbar*gbar)+(upx*betay-upy*betax)/gbar)/(1.+beta2/gbar/gbar);
      // update the final velocity
      up = 2.*uxbar - upold;
      vp = 2.*uybar - vpold;
      wp = 2.*uzbar - wpold;
    }

    #ifdef __JDOTE_TEST__
    ubar[rest] = uptilde;
    vbar[rest] = vptilde;
    wbar[rest] = wptilde;
    #endif

    mirror(vct, xp, yp, zp, up, vp, wp,Bxl, Byl, Bzl);

    u[rest] = up;
    v[rest] = vp;
    w[rest] = wp;

    if (CFL_Particle) {
      // Control: particles are not allowed to have velocities larger than 
      // dx/dt
      double FAC = 0.4;
      if (u[rest] > dx/dt) {
        np_fast++;
        u[rest] = FAC*dx/dt;
      } else if (u[rest] < -dx/dt) {
        np_fast++;
        u[rest] = -FAC*dx/dt;
      }
  
      if (v[rest] > dy/dt) {
        np_fast++;
        v[rest] = FAC*dy/dt;
      } else if (v[rest] < -dy/dt) {
        np_fast++;
        v[rest] = -FAC*dy/dt;
      }
  
      if (grid->getNZN() > 3) {
        if (w[rest] > dz/dt) {
          np_fast++;
          w[rest] = FAC*dz/dt;
        } else if (w[rest] < -dz/dt) {
          np_fast++;
          w[rest] = -FAC*dz/dt;
        }
      }
    }

    if (EMf->getParticleExternalForce()) {
      double vv = sqrt(up*up+vp*vp+wp*wp);
      if (vv > 0.7) {
        u[rest] = u[rest]*0.7/vv;
        v[rest] = v[rest]*0.7/vv;
        w[rest] = w[rest]*0.7/vv;
      }
    }
  }

//  if (np_fast > 0) printf("WARNING: %d particles in proc %d had a very large velocity. They have been fixed\n", np_fast, rank);

  return (0);                   // exit succcesfully (hopefully) 
}


int Particles3D::updatePosition(Grid * grid, VirtualTopology3D * vct, Field * EMf) {

const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz;
double correct_x = 1.0;
double correct_y = 1.0;
double correct_z = 1.0;
double ***R= asgArr3(double, grid->getNXC(), grid->getNYC(), grid->getNZC(), EMf->getResDiv(ns));

double dxp = 0.0;
double dyp = 0.0;
double dzp = 0.0;
 double invSURF;
 double weight00;
 double weight01;
 double weight10;
 double weight11;

#pragma omp parallel for
#pragma simd                    // this just slows things down (why?)
  for (long long rest = 0; rest < nop; rest++) {
    double xp = x[rest];
    double yp = y[rest];
    double zp = z[rest];
    double gn = 1.0;
    if (Relativistic) gn = sqrt(1.+(u[rest]*u[rest]+v[rest]*v[rest]+w[rest]*w[rest])/c/c);
    double up = u[rest];
    double vp = v[rest];
    double wp = w[rest];
    // Compute correction factor
    // Find the cell the particle is in,
    // the ghost cell has center -0.5, labelled in me memory 0
    // the first active cell has center 0.5, labelled in memory 1

    // find the cell center to the left of the particles
    // a particle at 0.50001 should give center 0.5
    // that is labelled as 1

    //int ixc = int( floor((xp + 0.5 * dx) * inv_dx));
    //int iyc = int( floor((yp + 0.5 * dy) * inv_dy));
    //int izc = int( floor((zp + 0.5 * dz) * inv_dz));


    // correction factor computed based on the node in between the
    // two centers surrouding the particle
    // the centers are ixc and ixc+1
    // the node is ixn = ixc+1


//    bool CorrectCurrent= true;
//    if(CorrectCurrent){
//    correct_x = 1 - abs (xp / dx - (ixc+1));
//    correct_y = 1 - abs (yp / dy - (iyc+1));
//    correct_z = 1 - abs (zp / dz - (izc+1));
//    }

    if (ChargeConserving) {
      const double ixd = floor((xp - dx/2.0 - xstart) * inv_dx);
      const double iyd = floor((yp - dy/2.0 - ystart) * inv_dy);
      const double izd = floor((zp - dz/2.0 - zstart) * inv_dz);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);
  
      double xi[2], eta[2], zeta[2];
  
      // Difference along x
      eta [0] = yp - grid->getYC(ix  ,iy-1,iz  );
      zeta[0] = zp - grid->getZC(ix  ,iy  ,iz-1);
      eta [1] = grid->getYC(ix,iy,iz) - yp;
      zeta[1] = grid->getZC(ix,iy,iz) - zp;
      invSURF = 1.0/(dy*dz);
  
      double RxP = 0.0;
      double RxM = 0.0;
  
      weight00 = eta[0] * zeta[0] * invSURF;
      weight01 = eta[0] * zeta[1] * invSURF;
      weight10 = eta[1] * zeta[0] * invSURF;
      weight11 = eta[1] * zeta[1] * invSURF;
      //cout<< "weight  "<< weight00+ weight01 +weight10+weight11 << "   " <<endl;
      //cout<< "R=    "<<  R[ix][iy][iz]<< "    "<<  R[ix][iy][iz-1]<<"    "<<  R[ix][iy-1][iz]<< "    "<<  R[ix][iy-1][iz-1]<< endl;
  
      RxP = weight00 * (R[ix][iy][iz]         );
      RxP += weight01 * (R[ix][iy][iz - 1]     );
      RxP += weight10 * (R[ix][iy - 1][iz]     );
      RxP += weight11 * (R[ix][iy - 1][iz - 1] );
  
      RxM = weight00 * (R[ix - 1][iy][iz]         );
      RxM += weight01 * (R[ix - 1][iy][iz - 1]     );
      RxM += weight10 * (R[ix - 1][iy - 1][iz]     );
      RxM += weight11 * (R[ix - 1][iy - 1][iz - 1] );
      //
      // Difference along y
      //
      xi  [0] = xp - grid->getXC(ix-1,iy  ,iz  );
      zeta[0] = zp - grid->getZC(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXC(ix,iy,iz) - xp;
      zeta[1] = grid->getZC(ix,iy,iz) - zp;
      invSURF = 1.0/(dx*dz);
 
      double RyP = 0.0;
      double RyM = 0.0;
  
      weight00 = xi[0] *  zeta[0] * invSURF;
      weight01 = xi[0] *  zeta[1] * invSURF;
      weight10 = xi[1] *  zeta[0] * invSURF;
      weight11 = xi[1] *  zeta[1] * invSURF;
  
      //
      RyP = weight00 * (R[ix][iy][iz]             );
      RyP += weight01 * (R[ix][iy][iz - 1]         );
      RyP += weight10 * (R[ix - 1][iy][iz]         );
      RyP += weight11 * (R[ix - 1][iy][iz - 1]     );
  
      //
      RyM = weight00 * (R[ix][iy-1][iz]             );
      RyM += weight01 * (R[ix][iy-1][iz - 1]         );
      RyM += weight10 * (R[ix - 1][iy-1][iz]         );
      RyM += weight11 * (R[ix - 1][iy-1][iz - 1]     );
      //
  
      //
      // Difference along z
      //
 
      double RzP = 0.0;
      double RzM = 0.0;
 
      xi  [0] = xp - grid->getXC(ix-1,iy  ,iz  );
      eta [0] = yp - grid->getYC(ix  ,iy-1,iz  );
      xi  [1] = grid->getXC(ix,iy,iz) - xp;
      eta [1] = grid->getYC(ix,iy,iz) - yp;
      invSURF = 1.0/(dx*dy);
 
      weight00 = xi[0] * eta[0] * invSURF;
      weight01 = xi[0] * eta[1] * invSURF;
      weight10 = xi[1] * eta[0] * invSURF;
      weight11 = xi[1] * eta[1] * invSURF;
      //
      RzP = weight00 * (R[ix][iy][iz]             );
      RzP += weight01 * (R[ix][iy - 1][iz]         );
      RzP += weight10 * (R[ix - 1][iy][iz]         );
      RzP += weight11 * (R[ix - 1][iy - 1][iz]     );
  
      RzM = weight00 * (R[ix][iy][iz-1]             );
      RzM += weight01 * (R[ix][iy - 1][iz-1]         );
      RzM += weight10 * (R[ix - 1][iy][iz-1]         );
      RzM += weight11 * (R[ix - 1][iy - 1][iz-1]     );
      //
      // End of interpolation
  
      dxp = 0.25 * (RxP - RxM) * dx;
      //cout << RxP <<"   "<< RxM<< "   "<< dxp/dx << endl;
      double limiter = 1.0;
      dxp = -dxp / abs(dxp+1e-10) * min(abs(dxp),abs(up/gn*dt)/limiter);
  
      dyp = 0.25 * (RyP - RyM) * dy;
      dyp = -dyp / abs(dyp+1e-10) * min(abs(dyp),abs(vp/gn*dt)/limiter);
  
      dzp = 0.25 * (RzP - RzM) * dz;
      dzp = -dzp / abs(dzp+1e-10) * min(abs(dzp),abs(wp/gn*dt)/limiter);
    }

    //cout << xp << ";  " << ixc << ";  "<< correct_x << ";  " << correct_y << ";  "<< correct_z << endl;

    // Update the positions with the new velocity
    xp = x[rest] + up/gn * dt * correct_x + dxp;
    yp = y[rest] + vp/gn * dt * correct_y + dyp;
    zp = z[rest] + wp/gn * dt * correct_z + dzp;

    if (Cylindrical == 1) {
       double gamma = atan2(zp,xp);
       xp=xp*cos(gamma)+zp*sin(gamma);
       zp=0.0;
       double uprot=up*cos(gamma)+wp*sin(gamma);
       wp=-up*sin(gamma)+wp*cos(gamma);
       up=uprot;
     }

     x[rest] = xp;
     y[rest] = yp;
     z[rest] = zp;
     u[rest] = up;
     v[rest] = vp;
     w[rest] = wp;
  }                             // END OF ALL THE PARTICLES

  fixPosition();

  // ********************//
  // COMMUNICATION 
  // *******************//
  // timeTasks.start_communicate();
  const int avail = communicate(vct);
  if (avail < 0)
    return (-1);
  MPI_Barrier(MPI_COMM_WORLD);
  // communicate again if particles are not in the correct domain
  while (isMessagingDone(vct) > 0) {
    // COMMUNICATION
    const int avail = communicate(vct);
    if (avail < 0)
      return (-1);
    MPI_Barrier(MPI_COMM_WORLD);
  }
  // timeTasks.addto_communicate();
  
  return (0);                   // exit succcesfully (hopefully) 
}

/*! Gauss's law correction, Chen & Toth (2019) Sec. 2.3.2, eqs. (44)-(45) and (48).
 *  dx_p = -epsilon grad(phi) / (4 pi gamma rho_e,g), each component limited to GaussMaxShift cells.
 *  grad(phi) at the particle: difference of phi between the two cell centers that bracket the
 *  particle, linearly interpolated in the transverse directions (Sec. 2.3.3, Fig. 2).
 *  rho_e,g: electron charge density at the node closest to the particle.
 *  The minus sign follows from charge conservation, drho = -div(rho_e dx_p); eq. (41) of the paper
 *  is written with the opposite sign. */
int Particles3D::correctPositionGauss(Grid * grid, VirtualTopology3D * vct, Field * EMf, Collective * col, long long &nclip) {
  double ***phi  = EMf->getPhiGauss();
  double ***rhoe = EMf->getRhoeGauss();
  const double coef  = -col->getGaussEpsilon() / (4.0 * M_PI * col->getGaussGamma());
  const double maxdx = col->getGaussMaxShift() * dx;
  const double maxdy = col->getGaussMaxShift() * dy;
  const double maxdz = col->getGaussMaxShift() * dz;
  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz;
  long long clipped = 0;

#pragma omp parallel for reduction(+:clipped)
  for (long long ip = 0; ip < nop; ip++) {
    const double xp = x[ip];
    const double yp = y[ip];
    const double zp = z[ip];

    // cell centers bracketing the particle: ic-1 and ic
    const int ix = 2 + int (floor((xp - dx/2.0 - xstart) * inv_dx));
    const int iy = 2 + int (floor((yp - dy/2.0 - ystart) * inv_dy));
    const int iz = 2 + int (floor((zp - dz/2.0 - zstart) * inv_dz));

    // linear weights between the two bracketing centers: w[1] for ic, w[0] for ic-1
    const double wx1 = (xp - grid->getXC(ix-1, iy, iz)) * inv_dx, wx0 = 1.0 - wx1;
    const double wy1 = (yp - grid->getYC(ix, iy-1, iz)) * inv_dy, wy0 = 1.0 - wy1;
    const double wz1 = (zp - grid->getZC(ix, iy, iz-1)) * inv_dz, wz0 = 1.0 - wz1;

    // d(phi)/dx: phi on the faces x = xc(ix) and x = xc(ix-1), interpolated in y and z
    const double phiXP = wy0*wz0*phi[ix  ][iy-1][iz-1] + wy0*wz1*phi[ix  ][iy-1][iz] + wy1*wz0*phi[ix  ][iy][iz-1] + wy1*wz1*phi[ix  ][iy][iz];
    const double phiXM = wy0*wz0*phi[ix-1][iy-1][iz-1] + wy0*wz1*phi[ix-1][iy-1][iz] + wy1*wz0*phi[ix-1][iy][iz-1] + wy1*wz1*phi[ix-1][iy][iz];
    const double phiYP = wx0*wz0*phi[ix-1][iy  ][iz-1] + wx0*wz1*phi[ix-1][iy  ][iz] + wx1*wz0*phi[ix][iy  ][iz-1] + wx1*wz1*phi[ix][iy  ][iz];
    const double phiYM = wx0*wz0*phi[ix-1][iy-1][iz-1] + wx0*wz1*phi[ix-1][iy-1][iz] + wx1*wz0*phi[ix][iy-1][iz-1] + wx1*wz1*phi[ix][iy-1][iz];
    const double phiZP = wx0*wy0*phi[ix-1][iy-1][iz  ] + wx0*wy1*phi[ix-1][iy][iz  ] + wx1*wy0*phi[ix][iy-1][iz  ] + wx1*wy1*phi[ix][iy][iz  ];
    const double phiZM = wx0*wy0*phi[ix-1][iy-1][iz-1] + wx0*wy1*phi[ix-1][iy][iz-1] + wx1*wy0*phi[ix][iy-1][iz-1] + wx1*wy1*phi[ix][iy][iz-1];

    // electron charge density at the closest node
    const int nx = 1 + int (floor((xp - xstart) * inv_dx + 0.5));
    const int ny = 1 + int (floor((yp - ystart) * inv_dy + 0.5));
    const int nz = 1 + int (floor((zp - zstart) * inv_dz + 0.5));
    const double rho_e = rhoe[nx][ny][nz];
    if (rho_e >= 0.0) continue;

    double d[3] = {coef * (phiXP - phiXM) * inv_dx / rho_e,
                   coef * (phiYP - phiYM) * inv_dy / rho_e,
                   coef * (phiZP - phiZM) * inv_dz / rho_e};
    const double dmax[3] = {maxdx, maxdy, maxdz};
    bool clip = false;
    for (int c = 0; c < 3; c++)
      if (fabs(d[c]) > dmax[c]) {
        d[c] = (d[c] > 0.0 ? dmax[c] : -dmax[c]);
        clip = true;
      }
    if (clip) clipped++;

    x[ip] = xp + d[0];
    y[ip] = yp + d[1];
    z[ip] = zp + d[2];
  }
  nclip = clipped;

  fixPosition();

  // communicate the particles that left the domain, as in updatePosition
  const int avail = communicate(vct);
  if (avail < 0)
    return (-1);
  MPI_Barrier(MPI_COMM_WORLD);
  while (isMessagingDone(vct) > 0) {
    const int avail = communicate(vct);
    if (avail < 0)
      return (-1);
    MPI_Barrier(MPI_COMM_WORLD);
  }
  return (0);
}

int Particles3D::mover_PC_sub(Grid * grid, VirtualTopology3D * vct, Field * EMf) {
  if (vct->getCartesian_rank() == 0) {
    cout << "*** MOVER P-C species " << ns << " ***" << NiterMover << " ITERATIONS   ****" << endl;
  }
  double start_mover_PC = MPI_Wtime();
  double weights[2][2][2];
  double ***Ex = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEx());
  double ***Ey = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEy());
  double ***Ez = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEz());
  double ***Bx = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx());
  double ***By = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy());
  double ***Bz = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz());

  double ***Bx_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx_ext());
  double ***By_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy_ext());
  double ***Bz_ext = asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz_ext());

  double Fext = EMf->getFext();

  // const double dto2 = .5 * dt, qomdt2 = qom * dto2 / c;
  // don't bother trying to push any particles simultaneously;
  // MIC already does vectorization automatically, and trying
  // to do it by hand only hurts performance.
//#pragma omp parallel for
//#pragma simd                    // this just slows things down (why?)

  for (long long rest = 0; rest < nop; rest++) {
    // copy the particle
    double xp = x[rest];
    double yp = y[rest];
    double zp = z[rest];
    double up = u[rest];
    double vp = v[rest];
    double wp = w[rest];
    const double xptilde = x[rest];
    const double yptilde = y[rest];
    const double zptilde = z[rest];
    double uptilde;
    double vptilde;
    double wptilde;

    double Exl = 0.0;
    double Eyl = 0.0;
    double Ezl = 0.0;
    double Bxl = 0.0;
    double Byl = 0.0;
    double Bzl = 0.0;
    int ix;
    int iy;
    int iz;

    // BEGIN OF SUBCYCLING LOOP

    get_weights(grid, xp, yp, zp, ix, iy, iz, weights);
    get_Bl(weights, ix, iy, iz, Bxl, Byl, Bzl, Bx, By, Bz, Bx_ext, By_ext, Bz_ext, Fext);

    const double B_mag      = sqrt(Bxl*Bxl+Byl*Byl+Bzl*Bzl);
    double       dt_sub     = M_PI*c/(4*abs(qom)*B_mag);
    const int    sub_cycles = int(dt/dt_sub) + 1;

    dt_sub = dt/double(sub_cycles);
    
    const double dto2 = .5 * dt_sub, qomdt2 = qom * dto2 / c;
    
    // if (sub_cycles>1) cout << " >> sub_cycles = " << sub_cycles << endl;

    for (int cyc_cnt = 0; cyc_cnt < sub_cycles; cyc_cnt++) {

      // calculate the average velocity iteratively
      int nit = NiterMover;
      if (sub_cycles > 2*NiterMover) nit = 1;

      for (int innter = 0; innter < nit; innter++) {
        // interpolation G-->P

        get_weights(grid, xp, yp, zp, ix, iy, iz, weights);
        get_Bl(weights, ix, iy, iz, Bxl, Byl, Bzl, Bx, By, Bz, Bx_ext, By_ext, Bz_ext, Fext);
        get_El(weights, ix, iy, iz, Exl, Eyl, Ezl, Ex, Ey, Ez);

        // end interpolation
        const double omdtsq = qomdt2 * qomdt2 * (Bxl * Bxl + Byl * Byl + Bzl * Bzl);
        const double denom = 1.0 / (1.0 + omdtsq);
        // solve the position equation
        const double ut = up + qomdt2 * Exl;
        const double vt = vp + qomdt2 * Eyl;
        const double wt = wp + qomdt2 * Ezl;
        const double udotb = ut * Bxl + vt * Byl + wt * Bzl;
        // solve the velocity equation 
        uptilde = (ut + qomdt2 * (vt * Bzl - wt * Byl + qomdt2 * udotb * Bxl)) * denom;
        vptilde = (vt + qomdt2 * (wt * Bxl - ut * Bzl + qomdt2 * udotb * Byl)) * denom;
        wptilde = (wt + qomdt2 * (ut * Byl - vt * Bxl + qomdt2 * udotb * Bzl)) * denom;
        // update position
        xp = xptilde + uptilde * dto2;
        yp = yptilde + vptilde * dto2;
        zp = zptilde + wptilde * dto2;
      }                           // end of iteration
      // update the final position and velocity
      up = 2.0 * uptilde - u[rest];
      vp = 2.0 * vptilde - v[rest];
      wp = 2.0 * wptilde - w[rest];
      xp = xptilde + uptilde * dt_sub;
      yp = yptilde + vptilde * dt_sub;
      zp = zptilde + wptilde * dt_sub;
      x[rest] = xp;
      y[rest] = yp;
      z[rest] = zp;
      u[rest] = up;
      v[rest] = vp;
      w[rest] = wp;
    } // END  OF SUBCYCLING LOOP
  }                             // END OF ALL THE PARTICLES

  // ********************//
  // COMMUNICATION 
  // *******************//
  // timeTasks.start_communicate();
  const int avail = communicate(vct);
  if (avail < 0)
    return (-1);
  MPI_Barrier(MPI_COMM_WORLD);
  // communicate again if particles are not in the correct domain
  while (isMessagingDone(vct) > 0) {
    // COMMUNICATION
    const int avail = communicate(vct);
    if (avail < 0)
      return (-1);
    MPI_Barrier(MPI_COMM_WORLD);
  }
  // timeTasks.addto_communicate();
  return (0);                   // exit succcesfully (hopefully) 
}

#ifdef _WITH_SAME_CHARGE_
/**Assign one specific articles in a uniform array within a cell using Fluid data **/
inline void Particles3D::AssignParticleFluid(long long& counter, int i, int j, int k, Grid* grid, Field* EMf){
  double harvest;
  double prob, theta, sign;

  double volref;
  if (Cylindrical) volref = M_PI*dy*dx*dx;
  else volref = dx*dy*dz;

  double Qpart = (qom/fabs(qom))*((rhoINIT/(4*M_PI)) / npcel) * volref;

  double M_rho = EMf->getRHOcs_rs(i, j, k, ns);
  //  double M_u0  = EMf->getJxcs_rs(i,j,k,ns)/(M_rho+1e-10*qom);
  //  double M_v0  = EMf->getJycs_rs(i,j,k,ns)/(M_rho+1e-10*qom);
  //  double M_w0  = EMf->getJzcs_rs(i,j,k,ns)/(M_rho+1e-10*qom);
    double M_u0  = EMf->getUxs_rs(i,j,k,ns);
    double M_v0  = EMf->getUys_rs(i,j,k,ns);
    double M_w0  = EMf->getUzs_rs(i,j,k,ns);
  //  double M_uth = sqrt(abs(EMf->getTx_rs(i,j,k,ns)/M_rho - M_u0*M_u0)) ;
  //  double M_vth = sqrt(abs(EMf->getTy_rs(i,j,k,ns)/M_rho - M_v0*M_v0)) ;
  //  double M_wth = sqrt(abs(EMf->getTz_rs(i,j,k,ns)/M_rho - M_w0*M_w0)) ;
    double M_uth = EMf->getTx_rs(i,j,k,ns);
    double M_vth = EMf->getTy_rs(i,j,k,ns);
    double M_wth = EMf->getTz_rs(i,j,k,ns);

  M_uth = min(M_uth, uth);
  M_vth = min(M_vth, vth);
  M_wth = min(M_wth, wth);
  // The module of rho to be used for computing the charge
  double M_rho_abs = fabs(EMf->getRHOcs_rs(i, j, k, ns));
  if (M_rho_abs > 1e-10) {
    double Qcell = M_rho / grid->getInvVOLc(i,j,k);
    int npl = (int)(Qcell/Qpart);
    for (int ii = 0; ii < npl; ii++) {
      x[counter] = drand48() * dx  + grid->getXN(i, j, k);  
      y[counter] = drand48() * dy  + grid->getYN(i, j, k);
      z[counter] = drand48() * dz  + grid->getZN(i, j, k);
      // q = charge
      q[counter] = Qpart;

      GenerateUVW(counter, M_u0, M_v0, M_w0, M_uth, M_vth, M_wth, grid);

      if (TrackParticleID) {
        partID[counter]   = npTracked;
        partRank[counter] = rank;
        npTracked++;
      }
      counter++;
    }
  }
}

#else
/**Assign one specific articles in a uniform array within a cell using Fluid data **/
inline void Particles3D::AssignParticleFluid(long long& seed, long long& counter, int i, int j, int k, Grid* grid, Field* EMf){
  double vthx, vthy, vthz;
  double M_uth, M_vth, M_wth;


  //double M_rho = EMf->getRHOcs_rs(i, j, k, ns);
//  double M_u0  = EMf->getJxcs_rs(i,j,k,ns)/(M_rho+1e-10*qom);
//  double M_v0  = EMf->getJycs_rs(i,j,k,ns)/(M_rho+1e-10*qom);
//  double M_w0  = EMf->getJzcs_rs(i,j,k,ns)/(M_rho+1e-10*qom);
  //double M_u0  = EMf->getUxs_rs(i,j,k,ns);
  //double M_v0  = EMf->getUys_rs(i,j,k,ns);
  //double M_w0  = EMf->getUzs_rs(i,j,k,ns);
//  double M_uth = sqrt(abs(EMf->getTx_rs(i,j,k,ns)/M_rho - M_u0*M_u0)) ;
//  double M_vth = sqrt(abs(EMf->getTy_rs(i,j,k,ns)/M_rho - M_v0*M_v0)) ;
//  double M_wth = sqrt(abs(EMf->getTz_rs(i,j,k,ns)/M_rho - M_w0*M_w0)) ;
  //double M_uth = sqrt(EMf->getTx_rs(i,j,k,ns));
  //double M_vth = sqrt(EMf->getTy_rs(i,j,k,ns));
  //double M_wth = sqrt(EMf->getTz_rs(i,j,k,ns));

  // The module of rho to be used for computing the charge
  double M_rho_abs = fabs(EMf->getRHOcs_rs(i, j, k, ns));
  //cout << "NON Symmetric FlromFLuid"<< M_rho_abs << endl;
  if (M_rho_abs > 1e-10) {
    for (int ii = 0; ii < npcelx; ii++){
      for (int jj = 0; jj < npcely; jj++){
        for (int kk = 0; kk < npcelz; kk++) {
          //x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);
          //y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
          //z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
          x[counter] = Drand48(seed)*dx + grid->getXN(i,j,k);
          y[counter] = Drand48(seed)*dy + grid->getYN(i,j,k);
          z[counter] = Drand48(seed)*dz + grid->getZN(i,j,k);

          double M_rho = EMf->getRHOs_rs(grid, x[counter], y[counter], z[counter], ns);
          double M_u0  = EMf->getUxs_rs(grid, x[counter], y[counter], z[counter], ns);
          double M_v0  = EMf->getUys_rs(grid, x[counter], y[counter], z[counter], ns);
          double M_w0  = EMf->getUzs_rs(grid, x[counter], y[counter], z[counter], ns);
          M_uth = sqrt(EMf->getVthxs_rs(grid, x[counter], y[counter], z[counter], ns));
          M_vth = sqrt(EMf->getVthys_rs(grid, x[counter], y[counter], z[counter], ns));
          M_wth = sqrt(EMf->getVthzs_rs(grid, x[counter], y[counter], z[counter], ns));
          //cout << "Species"<<M_rho <<" uth  "<<uth<<  endl;
          M_uth = min(M_uth, uth);
          M_vth = min(M_vth, vth);
          M_wth = min(M_wth, wth);


          // q = charge
          q[counter] = (qom / fabs(qom)) * (fabs(M_rho) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
          //q[counter] = (qom / fabs(qom)) * (M_rho_abs / npcel) * (1.0 / grid->getInvVOLc(i,j,k));


          GenerateUVW(counter, M_u0, M_v0, M_w0, M_uth, M_vth, M_wth, grid);



          if (TrackParticleID) {
            partID[counter]   = npTracked;
            partRank[counter] = rank;
            npTracked++;
          }
          counter++;
        }
      }
    }
  }
}
#endif

inline void Particles3D::GenerateUVW(long long& counter, double M_u0, double M_v0, double M_w0, double M_uth, double M_vth, double M_wth, Grid* grid){
  double harvest;
  double prob, theta, sign;
  double vthx, vthy, vthz;
  double vel, weight;
  double vmin = - k_kappa ;
  double vmax = k_kappa;

  // If negative thermal speed in input file - use them
    // If positive thermal speed in the input file  -set them as minimum values
    if(uth>0){
      M_uth = min(M_uth, uth);
    }
    else{
      M_uth = -uth;
    }

    if(vth>0){
      M_vth = min(M_vth, vth);
    }
    else{
      M_vth = -vth;
    }
    if(wth>0){

      M_wth = min(M_wth, wth);
    }
    else{
      M_wth = -wth;
    }

/*
 * Options:
 * 1 -
 * 2 - Power law tail (only the tail with v>vth is generated)
 * 3 - Importance Sampling (uniform in v but with weights decided by importance sampling)
 * 0 or any other is standard Maxwellian
 */


  if(distr_type == 2){
    if(k_kappa<1.5) k_kappa = 2.0;
    double ax = M_uth*M_uth*2.0*(k_kappa-1.5)/k_kappa;
    double ay = M_vth*M_vth*2.0*(k_kappa-1.5)/k_kappa;
    double az = M_wth*M_wth*2.0*(k_kappa-1.5)/k_kappa;
    //
    // Rejection method to ensure only the tail is done
    //
    vthx = M_uth;
    vthy = M_vth;
    vthz = M_wth;
    //cout << "Test"<<vthx <<"  "<<vthy<< "   "<< vthz<< endl;
    int iatt = 0;
    while (iatt<=100){
      iatt +=1;
      // u
      harvest = rand() / (double) RAND_MAX;
      theta = 2.0 * M_PI * harvest;
      harvest = rand() / (double) RAND_MAX;

      vthx=sqrt(k_kappa*ax*(pow(harvest,-1.0/(k_kappa-0.5))-1.0))*cos(theta);

      harvest = rand() / (double) RAND_MAX;
      theta = 2.0 * M_PI * harvest;
      harvest = rand() / (double) RAND_MAX;

      vthy=sqrt(k_kappa*ay*(pow(harvest,-1.0/(k_kappa-0.5))-1.0))*cos(theta);

      harvest = rand() / (double) RAND_MAX;
      theta = 2.0 * M_PI * harvest;
      harvest = rand() / (double) RAND_MAX;

      vthz=sqrt(k_kappa*az*(pow(harvest,-1.0/(k_kappa-0.5))-1.0))*cos(theta);

      if( vthx > M_uth || vthy > M_vth || vthz > M_wth ) iatt=101;
    }

    //             if(abs(vpar)>sqrt(apar)*10) cout << "vpar=" << vpar << endl;
    //             if(abs(vperp)>sqrt(aperp)*10) cout << "vperp=" << vperp << endl;
    // Assuming now perp to be x and z and parallel y
    v[counter] = M_v0 + vthx;

    w[counter] = M_w0 + vthy;

    u[counter] = M_u0 + vthz;
    // Control: particles are not allowed to have velocitied larger than
    // dx/dt
    double FAC = 0.8;
    if (u[counter] > dx/dt) {
      u[counter] = FAC*dx/dt;
    } else if (u[counter] < -dx/dt) {
      u[counter] = -FAC*dx/dt;
    }

    if (v[counter] > dy/dt) {
      v[counter] = FAC*dy/dt;
    } else if (v[counter] < -dy/dt) {
      v[counter] = -FAC*dy/dt;
    }

    if (grid->getNZN() > 3) {
      if (w[counter] > dz/dt) {
        w[counter] = FAC*dz/dt;
      } else if (w[counter] < -dz/dt) {
        w[counter] = -FAC*dz/dt;
      }
    }
  }
  else if(distr_type == 3){
    // Importance Sampling (unform in velcoity space but with weights according to importance sampling)
    //if (vct->getCartesian_rank()==0){
    //  cout << "*** Generate using Importance Sampling Species " << ns << " ***" << endl;
    //}
    // u
    harvest = rand() / (double) RAND_MAX;
    vel =  ( 1.0 - 2.0 * harvest )/2 *(vmax-vmin);
    weight = (vmax-vmin) * exp(-vel*vel/2.0)/sqrt(2.0 * M_PI);
    u[counter] = M_u0 + M_uth * vel;
    // v
    harvest = rand() / (double) RAND_MAX;
    vel =  ( 1.0 - 2.0 * harvest )/2 *(vmax-vmin);
    weight = weight * (vmax-vmin) * exp(-vel*vel/2.0)/sqrt(2.0 * M_PI);

    v[counter] = M_v0 + M_vth * vel ;
    // w
    harvest = rand() / (double) RAND_MAX;
    vel =  ( 1.0 - 2.0 * harvest )/2 *(vmax-vmin);
    weight = weight * (vmax-vmin) * exp(-vel*vel/2.0)/sqrt(2.0 * M_PI);

    w[counter] = M_w0 + M_wth * vel;

    q[counter] *= weight;


  }
  else
    // Standard Maxwellian
  {
    // u
    harvest = rand() / (double) RAND_MAX;
    prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
    harvest = rand() / (double) RAND_MAX;
    theta = 2.0 * M_PI * harvest;
    u[counter] = M_u0 + M_uth * prob * cos(theta);
    // v
    v[counter] = M_v0 + M_vth * prob * sin(theta);
    // w
    harvest = rand() / (double) RAND_MAX;
    prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
    harvest = rand() / (double) RAND_MAX;
    theta = 2.0 * M_PI * harvest;
    w[counter] = M_w0 + M_wth * prob * cos(theta);
  }
}

/**Assign one specific articles in a uniform array within a cell using Fluid data **/
inline void Particles3D::AssignParticleFluidSymmetry(long long& seed, long long& counter, int i, int j, int k, Grid* grid, Field* EMf){
  double harvest;
  double prob, theta, sign;
  double vthx, vthy, vthz;
  double M_uth, M_vth, M_wth;
  double M_u0, M_v0, M_w0;
  double vel, weight;
  double vmin = - k_kappa ;
  double vmax = k_kappa;

  long long counter_local = counter;


  //cout << "Symmtric FlromFLuid"<< endl;

    for (int ii = 0; ii < npcelx; ii++){
      for (int jj = 0; jj < npcely; jj++){
        for (int kk = 0; kk < npcelz; kk++) {
          //x[counter] = (ii + .5) * (dx / npcelx) + grid->getXN(i, j, k);
          //y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, k);
          //z[counter] = (kk + .5) * (dz / npcelz) + grid->getZN(i, j, k);
          x[counter] = Drand48(seed)*dx + grid->getXN(i,j,k);
          y[counter] = Drand48(seed)*dy + grid->getYN(i,j,k);
          z[counter] = Drand48(seed)*dz + grid->getZN(i,j,k);
          x[counter+1] = x[counter];
          y[counter+1] = y[counter];
          z[counter+1] = z[counter];
          //cout << "Counter " << counter<< endl;

          double M_rho = EMf->getRHOs_rs(grid, x[counter], y[counter], z[counter], ns);
          M_u0  = EMf->getUxs_rs(grid, x[counter], y[counter], z[counter], ns);
          //cout <<"M_u0"<< M_u0<<endl;
          M_v0  = EMf->getUys_rs(grid, x[counter], y[counter], z[counter], ns);
          M_w0  = EMf->getUzs_rs(grid, x[counter], y[counter], z[counter], ns);
          M_uth = sqrt(EMf->getVthxs_rs(grid, x[counter], y[counter], z[counter], ns));
          M_vth = sqrt(EMf->getVthys_rs(grid, x[counter], y[counter], z[counter], ns));
          M_wth = sqrt(EMf->getVthzs_rs(grid, x[counter], y[counter], z[counter], ns));
          //cout << "Species rho=  "<<M_rho <<" x= "<<x[counter]<< " y= "<<y[counter]<< " z= "<<z[counter]<< endl;

          if (fabs(M_rho) > 1e-20) {


          // q = charge
          q[counter] = (qom / fabs(qom)) * (fabs(M_rho) / npcel) * (1.0 / grid->getInvVOLc(i,j,k))/2.0;
          q[counter+1] = q[counter];

          GenerateUVW(counter, M_u0, M_v0, M_w0, M_uth, M_vth, M_wth, grid);

          // generate specular particle
          u[counter+1] =  2 * M_u0 - u[counter];
          v[counter+1] =  2 * M_v0 - v[counter];
          w[counter+1] =  2 * M_w0 - w[counter];

          /*
          x[counter] += u[counter] * dt * Drand48(seed);
          y[counter] += v[counter] * dt * Drand48(seed);
          z[counter] += w[counter] * dt * Drand48(seed);
          x[counter+1] += u[counter+1] * dt * Drand48(seed);
          y[counter+1] += v[counter+1] * dt * Drand48(seed);
          z[counter+1] += w[counter+1] * dt * Drand48(seed);
*/
          if (TrackParticleID) {
            partID[counter]   = npTracked;
            partRank[counter] = rank;
            npTracked++;
            partID[counter+1]   = npTracked;
            partRank[counter+1] = rank;
            npTracked++;
          }

          counter +=2;
        }
        }
      }
    }

    }


int Particles3D::shiftParticles(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is, int xdir, int ydir, int zdir){

  /* -- NOTE: Hardcoded option -- */
  enum {LINEAR,INITIAL,FFIELD,ONE};
  int rtype = ONE;
  /* -- END NOTE -- */

  /* ------------------- */
  /* Shift the particles */
  /* ------------------- */

  for (int i=0; i<nop; i++){
    x[i] += xdir*dx;
    y[i] += ydir*dy;
    z[i] += zdir*dz;
  }

  /* -------------------------------------- */
  /* Inject new particles in the void cells */
  /* -------------------------------------- */

  if (vct->getCartesian_rank()==0){
    cout << "*** Repopulatate species " << ns << " in the new empty layer***" << endl;
  }
  double harvest;
  double  FourPI =16*atan(1.0);
  int avail;
  long long store_nop=nop;

  ////////////////////////
  // INJECTION FROM XLEFT
  ////////////////////////
  if (vct->getXleft_neighbor() == MPI_PROC_NULL && xdir == 1){ // use Field topology in this case
    long long particles_index=0;
    long long nplast = nop-1;

    while (particles_index < nplast+1) {
      if (x[particles_index] > Lx) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }

    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i<=1; i++)
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              x[particles_index] = (ii + 0.5) * (dx / npcelx) + grid->getXN(i, j, k);  
              y[particles_index] = (jj + 0.5) * (dy / npcely) + grid->getYN(i, j, k);
              z[particles_index] = (kk + 0.5) * (dz / npcelz) + grid->getZN(i, j, k);
              //x[particles_index] = dx*(rand() / (double) RAND_MAX) + grid->getXN(i, j, k);  
              //y[particles_index] = dy*(rand() / (double) RAND_MAX) + grid->getYN(i, j, k);
              //z[particles_index] = dz*(rand() / (double) RAND_MAX) + grid->getZN(i, j, k);
              //x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
              //y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
              //z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
              // q = charge
              //q[particles_index] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              double rho = 1.0/FourPI;
              q[particles_index] = (qom / fabs(qom)) * (fabs(rho) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[particles_index] = u0 + uth * prob * cos(theta);
              v[particles_index] = v0 + vth * prob * sin(theta);
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[particles_index] = w0 + wth * prob * cos(theta);

              if (TrackParticleID) {
                partID[particles_index]   = npTracked;
                partRank[particles_index] = rank;
                npTracked++;
              }

              particles_index++;
      }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM XRIGHT
  ////////////////////////
  if (vct->getXright_neighbor() == MPI_PROC_NULL && xdir == -1){ // use Field topology in this case
    long long particles_index=0;
    long long nplast = nop-1;

    while (particles_index < nplast+1) {
      if (x[particles_index] < dx) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }

    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    int i = grid->getNXC()-2;
    for (int j=1; j< grid->getNYC()-1;j++)
      for (int k=1; k< grid->getNZC()-1;k++)
        for (int ii=0; ii < npcelx; ii++)
          for (int jj=0; jj < npcely; jj++)
            for (int kk=0; kk < npcelz; kk++){
              x[particles_index] = (ii + 0.5) * (dx / npcelx) + grid->getXN(i, j, k);  
              y[particles_index] = (jj + 0.5) * (dy / npcely) + grid->getYN(i, j, k);
              z[particles_index] = (kk + 0.5) * (dz / npcelz) + grid->getZN(i, j, k);
              //x[particles_index] = dx*(rand() / (double) RAND_MAX) + grid->getXN(i, j, k);  
              //y[particles_index] = dy*(rand() / (double) RAND_MAX) + grid->getYN(i, j, k);
              //z[particles_index] = dz*(rand() / (double) RAND_MAX) + grid->getZN(i, j, k);
              //x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
              //y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
              //z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
              // q = charge
              //q[particles_index] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              double rho = 1.0/FourPI;
              q[particles_index] = (qom / fabs(qom)) * (fabs(rho) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              u[particles_index] = 0 + uth * prob * cos(theta);
              v[particles_index] = 0 + vth * prob * sin(theta);
              harvest = rand() / (double) RAND_MAX;
              prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
              harvest = rand() / (double) RAND_MAX;
              theta = 2.0 * M_PI * harvest;
              w[particles_index] = 0 + wth * prob * cos(theta);

              if (TrackParticleID) {
                partID[particles_index]   = npTracked;
                partRank[particles_index] = rank;
                npTracked++;
              }

              particles_index++;
      }
    nop = particles_index;
  }

  fixPosition();
  //setLagrangianFrame(true);

  if (vct->getCartesian_rank()==0){
    cout << "*** SHIFT PARTICLES: number of particles from reference state " << nop << " ***" << endl;
  }

  //********************//
  // COMMUNICATION
  // *******************//
  avail = communicate(vct);
  if (avail < 0) return(-1);

  MPI_Barrier(MPI_COMM_WORLD);

  // communicate again if particles are not in the correct domain
  while(isMessagingDone(vct) >0){
    // COMMUNICATION
    avail = communicate(vct);
    if (avail < 0)
      return(-1);
    MPI_Barrier(MPI_COMM_WORLD);
  }

  return(0); // exit succcesfully (hopefully)
}

int Particles3D::particle_repopulator_rs(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is){


  long long seed = (rank + 1)*time(NULL) + ns;
  srand(seed);
  srand48(seed);

  if (vct->getCartesian_rank()==0){
    cout << "*** Repopulator species " << ns << " ***" << endl;
  }
  double  FourPI =16*atan(1.0);
  int avail;
  long long store_nop=nop;

  int ncr = 3;

  ////////////////////////
  // INJECTION FROM XLEFT
  ////////////////////////
  if (vct->getXleft_neighbor() == MPI_PROC_NULL && bcPfaceXleft == 2){ // use Field topology in this case
    long long particles_index=0;
    long long nplast = nop-1;

    while (particles_index < nplast+1) {
      if (x[particles_index] < ncr*dx ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }

    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i<=ncr ;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=1; k< grid->getNZC()-1;k++){
            if(SymmetricParticles)
              AssignParticleFluidSymmetry(seed, particles_index,i,j,k,grid,EMf);
            else
              AssignParticleFluid(seed, particles_index,i,j,k,grid,EMf);

              }
    nop = particles_index;
  }

  store_nop = nop;

  ////////////////////////
  // INJECTION FROM YLEFT
  ////////////////////////
  if (vct->getYleft_neighbor() == MPI_PROC_NULL  && bcPfaceYleft == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (y[particles_index] < ncr*dy ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=1; j<= ncr;j++)
        for (int k=1; k< grid->getNZC()-1;k++){
            if(SymmetricParticles)
              AssignParticleFluidSymmetry(seed, particles_index,i,j,k,grid,EMf);
            else
              AssignParticleFluid(seed, particles_index,i,j,k,grid,EMf);

              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM ZLEFT
  ////////////////////////
  if (vct->getZleft_neighbor() == MPI_PROC_NULL  && bcPfaceZleft == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (z[particles_index] < ncr*dz ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=1; k<=ncr;k++){
            if(SymmetricParticles)
              AssignParticleFluidSymmetry(seed, particles_index,i,j,k,grid,EMf);
            else
              AssignParticleFluid(seed, particles_index,i,j,k,grid,EMf);

              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM XRIGHT
  ////////////////////////
  if (vct->getXright_neighbor() == MPI_PROC_NULL  && bcPfaceXright == 2){
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (x[particles_index] > (Lx-ncr*dx) ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=(grid->getNXC()-ncr-1); i< grid->getNXC()-1;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=1; k< grid->getNZC()-1;k++){
            if(SymmetricParticles)
              AssignParticleFluidSymmetry(seed, particles_index,i,j,k,grid,EMf);
            else
              AssignParticleFluid(seed, particles_index,i,j,k,grid,EMf);

              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM YRIGHT
  ////////////////////////
  if (vct->getYright_neighbor() == MPI_PROC_NULL  && bcPfaceYright == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (y[particles_index] > (Ly-ncr*dy) ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=(grid->getNYC()-ncr-1); j< grid->getNYC()-1;j++)
        for (int k=1; k< grid->getNZC()-1;k++){
            if(SymmetricParticles)
              AssignParticleFluidSymmetry(seed, particles_index,i,j,k,grid,EMf);
            else
              AssignParticleFluid(seed, particles_index,i,j,k,grid,EMf);

              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM ZRIGHT
  ////////////////////////
  if (vct->getZright_neighbor() == MPI_PROC_NULL  && bcPfaceZright == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (z[particles_index] > (Lz-ncr*dz) ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=(grid->getNZC()-ncr-1); k< grid->getNZC()-1;k++){
            if(SymmetricParticles)
              AssignParticleFluidSymmetry(seed, particles_index,i,j,k,grid,EMf);
            else
              AssignParticleFluid(seed, particles_index,i,j,k,grid,EMf);

              }
    nop = particles_index;
  }

  if (vct->getCartesian_rank()==0){
    cout << "*** RS: number of particles from reference state " << nop << " ***" << endl;
  }

  //********************//
  // COMMUNICATION
  // *******************//
  avail = communicate(vct);
  if (avail < 0) return(-1);

  MPI_Barrier(MPI_COMM_WORLD);

  // communicate again if particles are not in the correct domain
  while(isMessagingDone(vct) >0){
    // COMMUNICATION
    avail = communicate(vct);
    if (avail < 0)
      return(-1);
    MPI_Barrier(MPI_COMM_WORLD);
  }

  return(0); // exit succcesfully (hopefully)
}


int Particles3D::particle_repopulator_Lambda(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is){


  long long seed = (rank + 1)*time(NULL) + ns;
  srand(seed);
  srand48(seed);

  if (vct->getCartesian_rank()==0){
    cout << "*** Repopulator Lambda species " << ns << " ***" << endl;
  }
  double  FourPI =16*atan(1.0);
  int avail;
  long long store_nop=nop;


  long long particles_index=0;
  long long nplast = nop-1;

  deleteParticlesLambdaCell(grid, vct, EMf);

  particles_index = nop;
    //particles_index;
    for (int i=1; i<=grid->getNXC()-1 ;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=1; k< grid->getNZC()-1;k++){
          if(EMf->getLambda(i,j,k)>0.01){

                //cout << "*** Lambda  "<< EMf->getLambda(i,j,k) << " ***" << endl;

                if(SymmetricParticles)
                  AssignParticleFluidSymmetry(seed, particles_index,i,j,k,grid,EMf);
                else
                  AssignParticleFluid(seed, particles_index,i,j,k,grid,EMf);

          }
              }
  nop = particles_index;


  if (vct->getCartesian_rank()==0){
    cout << "*** Repopulator LAMBDA: number of particles from reference state " << nop << " ***" << endl;
  }

  //********************//
  // COMMUNICATION
  // *******************//
  avail = communicate(vct);
  if (avail < 0) return(-1);

  MPI_Barrier(MPI_COMM_WORLD);

  // communicate again if particles are not in the correct domain
  while(isMessagingDone(vct) >0){
    // COMMUNICATION
    avail = communicate(vct);
    if (avail < 0)
      return(-1);
    MPI_Barrier(MPI_COMM_WORLD);
  }

  return(0); // exit succcesfully (hopefully)
}

int Particles3D::particle_repopulator(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is){

  /* -- NOTE: Hardcoded option -- */
  enum {LINEAR,INITIAL,FFIELD};
  int rtype = INITIAL;
  /* -- END NOTE -- */

  long long seed = (rank + 1)*time(NULL) + ns;
  srand(seed);
  srand48(seed);

  if (vct->getCartesian_rank()==0){
    cout << "*** Repopulator species " << ns << " ***" << endl;
  }
  double  FourPI =16*atan(1.0);
  int avail;
  long long store_nop=nop;

  int ncr = 3;

  ////////////////////////
  // INJECTION FROM XLEFT
  ////////////////////////
  if (vct->getXleft_neighbor() == MPI_PROC_NULL && bcPfaceXleft == 2){ // use Field topology in this case
    long long particles_index=0;
    long long nplast = nop-1;

    while (particles_index < nplast+1) {
      if (x[particles_index] < ncr*dx ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }

    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i<=ncr ;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=1; k< grid->getNZC()-1;k++)
          for (int ii=0; ii < npcelx; ii++)
            for (int jj=0; jj < npcely; jj++)
              for (int kk=0; kk < npcelz; kk++){
                //x[particles_index] = (ii + Drand48(seed))*(dx/npcelx) + grid->getXN(i,j,k);
                //y[particles_index] = (jj + Drand48(seed))*(dy/npcely) + grid->getYN(i,j,k);
                //z[particles_index] = (kk + Drand48(seed))*(dz/npcelz) + grid->getZN(i,j,k);
                x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
                y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
                z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
                //x[particles_index] = (ii + 0.5)*(dx/npcelx) + grid->getXN(i,j,k);
                //y[particles_index] = (jj + 0.5)*(dy/npcely) + grid->getYN(i,j,k);
                //z[particles_index] = (kk + 0.5)*(dz/npcelz) + grid->getZN(i,j,k);
                // q = charge
                /* ATTENTION: OVther methods can be use, i.e. using the values close to the boundary: */
                   double rho = 1.0/FourPI;
                   if (rtype==FFIELD)  rho = EMf->getRHOcs(i,j,k,is);
                   if (rtype==LINEAR)  rho = (0.1 + 0.9*(grid->getXC(i, j, k)/Lx)) / FourPI;
                   if (rtype==INITIAL) rho = rhoINJECT/FourPI;
                   q[particles_index] = (qom / fabs(qom))*(fabs(rho)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                // u
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                u[particles_index] = u0 + uth*prob*cos(theta);
                // v
                v[particles_index] = v0 + vth*prob*sin(theta);
                // w
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                w[particles_index] = w0 + wth*prob*cos(theta);

                if (Lagrangian == 1) {
                  u[particles_index] -= u_bulk;
                  v[particles_index] -= v_bulk;
                  w[particles_index] -= w_bulk;
                }
                if (TrackParticleID) {
                  partID[particles_index]   = npTracked;
                  partRank[particles_index] = rank;
                  npTracked++;
                }


                particles_index++ ;
              }
    nop = particles_index;
  }

  store_nop = nop;

  ////////////////////////
  // INJECTION FROM YLEFT
  ////////////////////////
  if (vct->getYleft_neighbor() == MPI_PROC_NULL  && bcPfaceYleft == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (y[particles_index] < 3.0*dy ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=1; j< 4;j++)
        for (int k=1; k< grid->getNZC()-1;k++)
          for (int ii=0; ii < npcelx; ii++)
            for (int jj=0; jj < npcely; jj++)
              for (int kk=0; kk < npcelz; kk++){
                //x[particles_index] = (ii + Drand48(seed))*(dx/npcelx) + grid->getXN(i,j,k);
                //y[particles_index] = (jj + Drand48(seed))*(dy/npcely) + grid->getYN(i,j,k);
                //z[particles_index] = (kk + Drand48(seed))*(dz/npcelz) + grid->getZN(i,j,k);
                x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
                y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
                z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
                // q = charge
                /* ATTENTION: OVther methods can be use, i.e. using the values close to the boundary: */
                   double rho = 1.0/FourPI;
                   if (rtype==FFIELD)  rho = EMf->getRHOcs(i,j,k,is);
                   if (rtype==LINEAR)  rho = (0.1 + 0.9*(grid->getXC(i, j, k)/Lx)) / FourPI;
                   if (rtype==INITIAL) rho = rhoINJECT/FourPI;
                   q[particles_index] = (qom / fabs(qom))*(fabs(rho)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                // u
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                u[particles_index] = u0 + uth*prob*cos(theta);
                // v
                v[particles_index] = v0 + vth*prob*sin(theta);
                // w
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                w[particles_index] = w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[particles_index]   = npTracked;
                  partRank[particles_index] = rank;
                  npTracked++;
                }

                if (Lagrangian == 1) {
                  u[particles_index] -= u_bulk;
                  v[particles_index] -= v_bulk;
                  w[particles_index] -= w_bulk;
                }

                particles_index++ ;
              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM ZLEFT
  ////////////////////////
  if (vct->getZleft_neighbor() == MPI_PROC_NULL  && bcPfaceZleft == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (z[particles_index] < 3.0*dz ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=1; k< 4;k++)
          for (int ii=0; ii < npcelx; ii++)
            for (int jj=0; jj < npcely; jj++)
              for (int kk=0; kk < npcelz; kk++){
                //x[particles_index] = (ii + Drand48(seed))*(dx/npcelx) + grid->getXN(i,j,k);
                //y[particles_index] = (jj + Drand48(seed))*(dy/npcely) + grid->getYN(i,j,k);
                //z[particles_index] = (kk + Drand48(seed))*(dz/npcelz) + grid->getZN(i,j,k);
                x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
                y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
                z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
                // q = charge
                /* ATTENTION: OVther methods can be use, i.e. using the values close to the boundary: */
                   double rho = 1.0/FourPI;
                   if (rtype==FFIELD)  rho = EMf->getRHOcs(i,j,k,is);
                   if (rtype==LINEAR)  rho = (0.1 + 0.9*(grid->getXC(i, j, k)/Lx)) / FourPI;
                   if (rtype==INITIAL) rho = rhoINJECT/FourPI;
                   q[particles_index] = (qom / fabs(qom))*(fabs(rho)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                // u
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                u[particles_index] = u0 + uth*prob*cos(theta);
                // v
                v[particles_index] = v0 + vth*prob*sin(theta);
                // w
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                w[particles_index] = w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[particles_index]   = npTracked;
                  partRank[particles_index] = rank;
                  npTracked++;
                }

                if (Lagrangian == 1) {
                  u[particles_index] -= u_bulk;
                  v[particles_index] -= v_bulk;
                  w[particles_index] -= w_bulk;
                }
                particles_index++ ;
              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM XRIGHT
  ////////////////////////
  if (vct->getXright_neighbor() == MPI_PROC_NULL  && bcPfaceXright == 2){
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (x[particles_index] > (Lx-ncr*dx) ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=(grid->getNXC()-ncr-1); i< grid->getNXC()-1;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=1; k< grid->getNZC()-1;k++)
          for (int ii=0; ii < npcelx; ii++)
            for (int jj=0; jj < npcely; jj++)
              for (int kk=0; kk < npcelz; kk++){
                //x[particles_index] = (ii + Drand48(seed))*(dx/npcelx) + grid->getXN(i,j,k);
                //y[particles_index] = (jj + Drand48(seed))*(dy/npcely) + grid->getYN(i,j,k);
                //z[particles_index] = (kk + Drand48(seed))*(dz/npcelz) + grid->getZN(i,j,k);
                x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
                y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
                z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
                // q = charge
                /* ATTENTION: OVther methods can be use, i.e. using the values close to the boundary: */
                   double rho = 1.0/FourPI;
                   if (rtype==FFIELD)  rho = EMf->getRHOcs(i,j,k,is);
                   if (rtype==LINEAR)  rho = (0.1 + 0.9*(grid->getXC(i, j, k)/Lx)) / FourPI;
                   if (rtype==INITIAL) rho = rhoINJECT/FourPI;
                   q[particles_index] = (qom / fabs(qom))*(fabs(rho)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                // u
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                u[particles_index] = u0 + uth*prob*cos(theta);
                // v
                v[particles_index] = v0 + vth*prob*sin(theta);
                // w
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                w[particles_index] = w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[particles_index]   = npTracked;
                  partRank[particles_index] = rank;
                  npTracked++;
                }

                if (Lagrangian == 1) {
                  u[particles_index] -= u_bulk;
                  v[particles_index] -= v_bulk;
                  w[particles_index] -= w_bulk;
                }
                particles_index++ ;
              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM YRIGHT
  ////////////////////////
  if (vct->getYright_neighbor() == MPI_PROC_NULL  && bcPfaceYright == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (y[particles_index] > (Ly-3.0*dy) ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=(grid->getNYC()-4); j< grid->getNYC()-1;j++)
        for (int k=1; k< grid->getNZC()-1;k++)
          for (int ii=0; ii < npcelx; ii++)
            for (int jj=0; jj < npcely; jj++)
              for (int kk=0; kk < npcelz; kk++){
                //x[particles_index] = (ii + Drand48(seed))*(dx/npcelx) + grid->getXN(i,j,k);
                //y[particles_index] = (jj + Drand48(seed))*(dy/npcely) + grid->getYN(i,j,k);
                //z[particles_index] = (kk + Drand48(seed))*(dz/npcelz) + grid->getZN(i,j,k);
                x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
                y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
                z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
                // q = charge
                /* ATTENTION: OVther methods can be use, i.e. using the values close to the boundary: */
                   double rho = 1.0/FourPI;
                   if (rtype==FFIELD)  rho = EMf->getRHOcs(i,j,k,is);
                   if (rtype==LINEAR)  rho = (0.1 + 0.9*(grid->getXC(i, j, k)/Lx)) / FourPI;
                   if (rtype==INITIAL) rho = rhoINJECT/FourPI;
                   q[particles_index] = (qom / fabs(qom))*(fabs(rho)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                // u
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                u[particles_index] = u0 + uth*prob*cos(theta);
                // v
                v[particles_index] = v0 + vth*prob*sin(theta);
                // w
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                w[particles_index] = w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[particles_index]   = npTracked;
                  partRank[particles_index] = rank;
                  npTracked++;
                }

                if (Lagrangian == 1) {
                  u[particles_index] -= u_bulk;
                  v[particles_index] -= v_bulk;
                  w[particles_index] -= w_bulk;
                }
                particles_index++ ;
              }
    nop = particles_index;
  }

  ////////////////////////
  // INJECTION FROM ZRIGHT
  ////////////////////////
  if (vct->getZright_neighbor() == MPI_PROC_NULL  && bcPfaceZright == 2)
  {
    long long particles_index=0;
    long long nplast = nop-1;
    while (particles_index < nplast+1) {
      if (z[particles_index] > (Lz-3.0*dz) ) {
        del_pack(particles_index,&nplast);
      } else {
        particles_index++;
      }
    }
    nop = nplast+1;
    particles_index = nop;
    double prob, theta, sign;
    //particles_index;
    for (int i=1; i< grid->getNXC()-1;i++)
      for (int j=1; j< grid->getNYC()-1;j++)
        for (int k=(grid->getNZC()-4); k< grid->getNZC()-1;k++)
          for (int ii=0; ii < npcelx; ii++)
            for (int jj=0; jj < npcely; jj++)
              for (int kk=0; kk < npcelz; kk++){
                //x[particles_index] = (ii + Drand48(seed))*(dx/npcelx) + grid->getXN(i,j,k);
                //y[particles_index] = (jj + Drand48(seed))*(dy/npcely) + grid->getYN(i,j,k);
                //z[particles_index] = (kk + Drand48(seed))*(dz/npcelz) + grid->getZN(i,j,k);
                x[particles_index] = Drand48(seed)*dx + grid->getXN(i,j,k);
                y[particles_index] = Drand48(seed)*dy + grid->getYN(i,j,k);
                z[particles_index] = Drand48(seed)*dz + grid->getZN(i,j,k);
                // q = charge
                /* ATTENTION: OVther methods can be use, i.e. using the values close to the boundary: */
                   double rho = 1.0/FourPI;
                   if (rtype==FFIELD)  rho = EMf->getRHOcs(i,j,k,is);
                   if (rtype==LINEAR)  rho = (0.1 + 0.9*(grid->getXC(i, j, k)/Lx)) / FourPI;
                   if (rtype==INITIAL) rho = rhoINJECT/FourPI;
                   q[particles_index] = (qom / fabs(qom))*(fabs(rho)/npcel)*(1.0/grid->getInvVOLc(i,j,k));
                // u
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                u[particles_index] = u0 + uth*prob*cos(theta);
                // v
                v[particles_index] = v0 + vth*prob*sin(theta);
                // w
                prob  = sqrt(-2.0*log(1.0-.999999*Drand48(seed)));
                theta = 2.0*M_PI*Drand48(seed);
                w[particles_index] = w0 + wth*prob*cos(theta);
                if (TrackParticleID) {
                  partID[particles_index]   = npTracked;
                  partRank[particles_index] = rank;
                  npTracked++;
                }

                if (Lagrangian == 1) {
                  u[particles_index] -= u_bulk;
                  v[particles_index] -= v_bulk;
                  w[particles_index] -= w_bulk;
                }
                particles_index++ ;
              }
    nop = particles_index;
  }

  if (vct->getCartesian_rank()==0){
    cout << "*** number of particles " << nop << " ***" << endl;
  }

  fixPosition();

  //********************//
  // COMMUNICATION
  // *******************//
  avail = communicate(vct);
  if (avail < 0) return(-1);

  MPI_Barrier(MPI_COMM_WORLD);

  // communicate again if particles are not in the correct domain
  while(isMessagingDone(vct) >0){
    // COMMUNICATION
    avail = communicate(vct);
    if (avail < 0)
      return(-1);
    MPI_Barrier(MPI_COMM_WORLD);
  }

  return(0); // exit succcesfully (hopefully)
}

/** apply a linear perturbation to particle distribution */
void Particles3D::linear_perturbation(double deltaBoB, double kx, double ky, double angle, double omega_r, double omega_i, double Ex_mod, double Ex_phase, double Ey_mod, double Ey_phase, double Ez_mod, double Ez_phase, double Bx_mod, double Bx_phase, double By_mod, double By_phase, double Bz_mod, double Bz_phase, Grid * grid, Field * EMf, VirtualTopology3D * vct) {

  double value1 = 0.0, value2 = 0.0, max_value = 0.0, min_value = 0.0, phi, n;
  long long counter = 0, total_generated = 0;
  bool rejected;
  double harvest, prob, theta;
  // rescaling of amplitudes according to deltaBoB //
  double alpha;
  double integral = 0.0;

  alpha = deltaBoB * sqrt(EMf->getBx(1, 1, 0) * EMf->getBx(1, 1, 0) + EMf->getBy(1, 1, 0) * EMf->getBy(1, 1, 0) + EMf->getBz(1, 1, 0) * EMf->getBz(1, 1, 0)) / sqrt(Bx_mod * Bx_mod + By_mod * By_mod + Bz_mod * Bz_mod);

  Ex_mod *= alpha;
  Ey_mod *= alpha;
  Ez_mod *= alpha;
  Bx_mod *= alpha;
  By_mod *= alpha;
  Bz_mod *= alpha;



  // find the maximum value of f=1+delta_f/f0
  for (double vpar = -2 * uth; vpar <= 2 * uth; vpar += 0.0005)
    for (double vperp = 1e-10; vperp <= 2 * vth; vperp += 0.0005)
      for (double X = xstart; X <= xend; X += 2 * grid->getDX())
        for (double Y = ystart; Y <= yend; Y += 2 * grid->getDY()) {
          value1 = 1 + delta_f(vpar, vperp, 0.0, X, Y, kx, ky, omega_r, omega_i, Ex_mod, Ex_phase, Ey_mod, Ey_phase, Ez_mod, Ez_phase, angle, EMf) / f0(vpar, vperp);

          if (value1 > max_value)
            max_value = value1;
        }

  max_value *= 3.2;
  phi = 1.48409;
  n = 2.948687;                 // security factor...
  if (ns == 1) {
    max_value *= 3.0;
    phi = -1.65858;
    n = 2.917946;
  }                             // security factor...
  cout << "max-value=" << max_value << " min-value=" << min_value << endl;

  /* initialize random generator */

  for (int i = 1; i < grid->getNXC() - 1; i++)
    for (int j = 1; j < grid->getNYC() - 1; j++)
      for (int ii = 0; ii < npcelx + (int) (2 * n * (cos(2 * M_PI * 0.4125 * grid->getXN(i, j, 0) + phi))); ii++)
        for (int jj = 0; jj < npcely; jj++) {
          x[counter] = (ii + .5) * (dx / (npcelx + (int) (2 * n * (cos(2 * M_PI * 0.4125 * grid->getXN(i, j, 0) + phi))))) + grid->getXN(i, j, 0);
          y[counter] = (jj + .5) * (dy / npcely) + grid->getYN(i, j, 0);
          q[counter] = (qom / fabs(qom)) * ((0.19635) / npcel) * (1.0 / invVOL);

          // apply rejection method in velocity space
          rejected = true;
          while (rejected) {
            total_generated++;
            harvest = rand() / (double) RAND_MAX;
            prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
            harvest = rand() / (double) RAND_MAX;
            theta = 2.0 * M_PI * harvest;
            // u
            u[counter] = u0 + uth * prob * cos(theta);
            // v
            v[counter] = v0 + vth * prob * sin(theta);
            // w
            harvest = rand() / (double) RAND_MAX;
            prob = sqrt(-2.0 * log(1.0 - .999999 * harvest));
            harvest = rand() / (double) RAND_MAX;
            theta = 2.0 * M_PI * harvest;
            w[counter] = w0 + wth * prob * cos(theta);

            // test: if rand < (1+delta_f/f0)/max_value --> accepted
            if (rand() / (double) RAND_MAX <= (1 + delta_f(u[counter], v[counter], w[counter], x[counter], y[counter], kx, ky, omega_r, omega_i, Ex_mod, Ex_phase, Ey_mod, Ey_phase, Ez_mod, Ez_phase, angle, EMf) / f0(u[counter], sqrt(v[counter] * v[counter] + w[counter] * w[counter]))) / max_value)
              rejected = false;

          }
          if (TrackParticleID) {
            partID[counter]   = npTracked;
            partRank[counter] = rank;
            npTracked++;
          }
          counter++;
        }
  nop = counter + 1;
  // if (vct->getCartesian_rank()==0)
  cout << "Rejection method: " << (counter + 1) / double (total_generated) * 100 << " % of particles are accepted for species " << ns << " counter=" << counter << endl;
}

/** Linear delta f for bi-maxwellian plasma */
double Particles3D::delta_f(double u, double v, double w, double x, double y, double kx, double ky, double omega_re, double omega_i, double Ex_mod, double Ex_phase, double Ey_mod, double Ey_phase, double Ez_mod, double Ez_phase, double theta, Field * EMf) {
  const complex < double >I(0.0, 1.0);
  const double vperp = sqrt(v * v + w * w);
  const double vpar = u;
  const double kpar = kx;
  double kperp;
  if (ky == 0.0)                // because this formula is not valid for exactly parallel
    kperp = 1e-9;
  else
    kperp = ky;
  const double om_c = qom / c * sqrt(EMf->getBx(1, 1, 0) * EMf->getBx(1, 1, 0) + EMf->getBy(1, 1, 0) * EMf->getBy(1, 1, 0)) / 2 / M_PI;
  const double phi = atan2(w, v);
  const double lambda = kperp * vperp / om_c;
  const complex < double >omega(omega_re, omega_i);

  const int lmax = 5;           // sum from -lmax to lmax

  double bessel_Jn_array[lmax + 2];
  double bessel_Jn_prime_array[lmax + 1];
  complex < double >a1[2 * lmax + 1], a2[2 * lmax + 1], a3[2 * lmax + 1];
  complex < double >factor, deltaf;

  // rotation of x,y
  double temp;
  temp = x;
  x = x * cos(theta) - y * sin(theta);
  y = temp * sin(theta) + y * cos(theta);


  /** for compilation issues comment this part: PUT in the math stuff */
  // calc_bessel_Jn_seq(lambda, lmax, bessel_Jn_array, bessel_Jn_prime_array);
  factor = (kpar * vperp / omega * df0_dvpar(vpar, vperp) + (1.0 - (kpar * vpar / omega)) * df0_dvperp(vpar, vperp));
  for (int l = -lmax; l < 0; l++) {  // negative index
    a1[l + lmax] = factor / lambda * pow(-1.0, -l) * bessel_Jn_array[-l];
    a1[l + lmax] *= (double) l;
    a2[l + lmax] = factor * I * 0.5 * pow(-1.0, -l) * (bessel_Jn_array[-l - 1] - bessel_Jn_array[-l + 1]);
    a3[l + lmax] = kperp / omega * (vpar * df0_dvperp(vpar, vperp) - vperp * df0_dvpar(vpar, vperp)) / lambda * pow(-1.0, -l) * bessel_Jn_array[-l];
    a3[l + lmax] *= (double) l;
    a3[l + lmax] += df0_dvpar(vpar, vperp) * pow(-1.0, -l) * bessel_Jn_array[-l];
  }

  for (int l = 0; l < lmax + 1; l++) { // positive index
    a1[l + lmax] = factor / lambda * bessel_Jn_array[l];
    a1[l + lmax] *= (double) l;
    a2[l + lmax] = factor * I * bessel_Jn_prime_array[l];
    a3[l + lmax] = kperp / omega * (vpar * df0_dvperp(vpar, vperp) - vperp * df0_dvpar(vpar, vperp)) / lambda * bessel_Jn_array[l];
    a3[l + lmax] *= (double) l;
    a3[l + lmax] += df0_dvpar(vpar, vperp) * bessel_Jn_array[l];
  }

  deltaf = std::complex<double>(0.0, 0.0);
  for (int l = -lmax; l < lmax + 1; l++) {
    deltaf += (a3[l + lmax] * Ex_mod * exp(I * Ex_phase) + a1[l + lmax] * Ey_mod * exp(I * Ey_phase) + a2[l + lmax] * Ez_mod * exp(I * Ez_phase)) / (kpar * vpar + l * om_c - omega) * exp(-I * phi * (double) l);
  }
  deltaf *= I * qom * exp(I * lambda * sin(phi)) * exp(I * (2 * M_PI * kx * x + 2 * M_PI * ky * y));

  return (real(deltaf));
}

double Particles3D::df0_dvpar(double vpar, double vperp) {
  double result;
  result = -2 * (vpar - u0) / uth / uth * exp(-(vperp * vperp / vth / vth + (vpar - u0) * (vpar - u0) / uth / uth));
  result *= 3.92e6 / pow(M_PI, 3 / 2) / vth / vth / uth;
  return (result);
}

double Particles3D::df0_dvperp(double vpar, double vperp) {
  double result;
  result = -2 * (vperp) / vth / vth * exp(-(vperp * vperp / vth / vth + (vpar - u0) * (vpar - u0) / uth / uth));
  result *= 3.92e6 / pow(M_PI, 3 / 2) / vth / vth / uth;
  return (result);
}

double Particles3D::f0(double vpar, double vperp) {
  double result;
  result = exp(-(vperp * vperp / vth / vth + (vpar - u0) * (vpar - u0) / uth / uth));
  result *= 3.92e6 / pow(M_PI, 3 / 2) / vth / vth / uth;
  return (result);
}

void Particles3D::RotatePlaneXY(double theta) {
  double temp, temp2;
  for (long long s = 0; s < nop; s++) {
    temp = u[s];
    temp2 = v[s];
    u[s] = temp * cos(theta) + v[s] * sin(theta);
    v[s] = -temp * sin(theta) + temp2 * cos(theta);
  }
}

/*! */
void Particles3D::applyDragInsideSphere(Grid * grid, VirtualTopology3D * vct, double R, double x_center, double y_center, double z_center){

  double ub2 = u_bulk*u_bulk + v_bulk*v_bulk + w_bulk*w_bulk;
  double drag = 0.01;

  bool twodim = false;
  if ( nzn == 4) twodim = true;

  long long np_current = 0;
  long long nplast     = nop-1;

  while (np_current < nplast+1){

    double xd = x[np_current] - x_center;
    double yd = y[np_current] - y_center;
    double zd = z[np_current] - z_center;
    if (twodim) zd = 0.0;

    if ( (xd*xd+yd*yd+zd*zd) < R*R ){
      u[np_current] *= drag;
      v[np_current] *= drag;
      w[np_current] *= drag;

      double v2 = u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current];

      if (v2 < 0.1*ub2)
        del_pack(np_current,&nplast);
      else
        np_current++;
    }
    else
      np_current++;
  }
  nop = nplast +1;
}

/*! Delete the particles inside the sphere with radius R and center x_center y_center and return the total charge removed */
void Particles3D::bounceParticlesOnSphere(Field* EMf, double R, double x_center, double y_center, double z_center){

  double ub2 = u_bulk*u_bulk + v_bulk*v_bulk + w_bulk*w_bulk;
  double dr = 0.1;

  bool twodim = false;
  if ( nzn == 4) twodim = true;

  long long np_current = 0;
  long long nplast     = nop-1;

  while (np_current < nplast+1){

    double xd = x[np_current] - x_center;
    double yd = y[np_current] - y_center;
    double zd = z[np_current] - z_center;

    if (twodim) zd = 0.0;

    double nd2 = xd*xd+yd*yd+zd*zd;
    double nd  = sqrt(nd2);

    double vprt[3];
    double norm[3];

    vprt[0] = u[np_current];
    vprt[1] = v[np_current];
    vprt[2] = w[np_current];
    norm[0] = xd/nd;
    norm[1] = yd/nd;
    norm[2] = zd/nd;

    double vn = dot(vprt,norm,3);

    if ( nd<R  && vn<0.0){
      u[np_current] = dr * (vprt[0] - 2*(vn)*norm[0]);
      v[np_current] = dr * (vprt[1] - 2*(vn)*norm[1]);
      w[np_current] = dr * (vprt[2] - 2*(vn)*norm[2]);

      double v2 = u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current];

      if (v2 < 0.001*ub2)
        del_pack(np_current,&nplast);
      else
        np_current++;
    }
    else {
      np_current++;
    }

  }
  nop = nplast +1;
}

/*! Delete the particles inside the sphere with radius R and center x_center y_center and return the total charge removed */
double Particles3D::deleteParticlesInsideSphere(Field* EMf, double R, double x_center, double y_center, double z_center){

  long long np_current = 0;
  long long nplast     = nop-1;

  bool twodim = false;
  if ( nzn == 4) twodim = true;

  while (np_current < nplast+1){

    double xd = x[np_current] - x_center;
    double yd = y[np_current] - y_center;
    double zd = z[np_current] - z_center;
    if (twodim) zd = 0.0;

    if ( (xd*xd+yd*yd+zd*zd) < R*R ){
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);

      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));
      EMf->addQrem(q[np_current], ix, iy, iz, ns);

      del_pack(np_current,&nplast);

    } else {
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);
}


/** Delete the particles outer multx*dx, multy*dy, multz*dz celles */
double Particles3D::deleteParticlesOuterFrame(Field* EMf, double multx, double multy, double multz){
  // calculate accumulated charge on the spacecraft
  long long np_current = 0, nplast = nop-1;
  if (Cylindrical == 1) {
    while (np_current < nplast+1) {
      if (x[np_current] > (Lx-multx*dx) ||
        y[np_current] < multy*dy || y[np_current] > (Ly-multy*dx)) {
        Q_removed += q[np_current];
        K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
        int ix = 1 + int (floor((x[np_current] - xstart) / dx));
        int iy = 1 + int (floor((y[np_current] - ystart) / dy));
        int iz = 1 + int (floor((z[np_current] - zstart) / dz));
        EMf->addQrem(q[np_current], ix, iy, iz, ns);

        del_pack(np_current,&nplast);
      } else {
        np_current++;
      }
    }
  } else {
    while (np_current < nplast+1) {
      if (x[np_current] < multx*dx || x[np_current] > (Lx-multx*dx) ||
          y[np_current] < multy*dy || y[np_current] > (Ly-multy*dy) ) {
          //z[np_current] < multz*dz || z[np_current] > (Lz-multz*dz)) {
        Q_removed += q[np_current];
        K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
        int ix = 1 + int (floor((x[np_current] - xstart) / dx));
        int iy = 1 + int (floor((y[np_current] - ystart) / dy));
        int iz = 1 + int (floor((z[np_current] - zstart) / dz));
        EMf->addQrem(q[np_current], ix, iy, iz, ns);
        del_pack(np_current,&nplast);
      } else {
        np_current++;
      }
    }
  }

  nop = nplast +1;
  return(Q_removed);
}

/** Delete the particles outer m cylinder of radius r */
double Particles3D::deleteParticlesOuterCylinderY(Field* EMf, double R, double center_x, double center_z) {
  // calculate accumulated charge on the spacecraft
  if (rank == 0) printf("Delete particles outside of a cylinder with r = %g\n", R);
  long long np_current = 0, nplast = nop-1;
  double R2 = R*R;
  while (np_current < nplast+1){
    double dst2;
    if (Cylindrical) {
       double xl = x[np_current] - center_x;
       dst2 = xl*xl;
    } else {
       double xl = x[np_current] - center_x;
       double zl = z[np_current] - center_z;
       dst2 = xl*xl + zl*zl;
    }
    if (dst2 > R2) {
      // delete the particle and pack the particle array, the value of nplast changes
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));
      EMf->addQrem(q[np_current], ix, iy, iz, ns);
      del_pack(np_current,&nplast);

    } else {
      // particle is still in the domain, procede with the next particle
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);

}

/** reflect the particles outer the cylinder of radius r */
double Particles3D::reflectParticlesOuterCylinderY(Field* EMf, double R, double center_x, double center_z) {
  // calculate accumulated charge on the spacecraft
  if (rank == 0) printf("Refelct particles outside of a cylinder with r = %g\n", R);
  double R2 = R*R;
  for (long long np_current=0; np_current < nop; np_current++){
    double dst2;
    if (Cylindrical) {
       double xl = x[np_current] - center_x;
       dst2 = xl*xl;
    } else {
       double xl = x[np_current] - center_x;
       double zl = z[np_current] - center_z;
       dst2 = xl*xl + zl*zl;
    }
    if (dst2 > R2) {
      if (Cylindrical) {
        u[np_current] *= -1;
        x[np_current] += u[np_current]*dt;
        y[np_current] += v[np_current]*dt;
      } else {
        double ukick = 3.0 *uth;
        double dst = 1e-10 + sqrt(dst2);
        u[np_current] = -ukick * (x[np_current]-center_x)/dst;
        w[np_current] = -ukick * (z[np_current]-center_z)/dst;
        x[np_current] += u[np_current]*dt ;
        y[np_current] += v[np_current]*dt ;
        z[np_current] += w[np_current]*dt ;
      }
    } 
  }
  return(0.0);

}

/** Delete the particles inside the sphere with radius R and center x_center y_center */
double Particles3D::deleteParticlesOutsideSphere(Field* EMf, double R, double x_center, double y_center, double z_center){
  // calculate accumulated charge on the spacecraft
  long long np_current = 0, nplast = nop-1;
  while (np_current < nplast+1){
    if (sqrt( pow(x[np_current] - x_center,2) + pow(y[np_current] - y_center,2) + pow(z[np_current] - z_center,2) ) > R){
      // delete the particle and pack the particle array, the value of nplast changes
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));
      EMf->addQrem(q[np_current], ix, iy, iz, ns);
      del_pack(np_current,&nplast);

    } else {
      // particle is still in the domain, procede with the next particle
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);
}

/** Delete the particles inside the torus with radius R and r and center x_center y_center z_center */
double Particles3D::deleteParticlesInsideTorus_XZ(Field* EMf, double D_torus, double d_torus, double x_center, double y_center, double z_center){
  // calculate accumulated charge on the spacecraft
  double R_torus = D_torus/2.0;
  double r_torus = d_torus/2.0;
  long long np_current = 0, nplast = nop-1;
  double R1 = R_torus - r_torus;
  double R2 = R_torus + r_torus;
  while (np_current < nplast+1){
    double r = sqrt(pow(x[np_current]-x_center,2) +  pow(z[np_current]-z_center,2));
    bool removed = false;
    if ( r > R1 && r < R2) {
      double zmax = sqrt(r_torus*r_torus - pow(R_torus - r,2));
      if (fabs(y[np_current] - y_center) < zmax) {
        // delete the particle and pack the particle array, the value of nplast changes
        Q_removed += q[np_current];
        K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
        int ix = 1 + int (floor((x[np_current] - xstart) / dx));
        int iy = 1 + int (floor((y[np_current] - ystart) / dy));
        int iz = 1 + int (floor((z[np_current] - zstart) / dz));
        EMf->addQrem(q[np_current], ix, iy, iz, ns);
        del_pack(np_current,&nplast);
        removed = true;
      }
    }
    if (!removed)  np_current++;
  }
  nop = nplast +1;
  return(Q_removed);
}

//** Delete the particles outside the cube with dimension L */
double Particles3D::deleteParticlesOutsideBox(Field* EMf, double L){
  // calculate accumulated charge on the spacecraft
  long long np_current = 0, nplast = nop-1;
  while (np_current < nplast+1){
    if (x[np_current] > L || x[np_current] < 0 ||
      y[np_current] > L || y[np_current] < 0 ||
      z[np_current] > L || z[np_current] < 0){
      // delete the particle and pack the particle array, the value of nplast changes
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));
      EMf->addQrem(q[np_current], ix, iy, iz, ns);
      del_pack(np_current,&nplast);

    } else {
      // particle is still in the domain, procede with the next particle
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);
}

//** Delete the particles inside the cube with dimension L */
double Particles3D::deleteParticlesInsideBox(Field* EMf, double xbeg, double xend, double ybeg, double yend, double zbeg, double zend){
  // calculate accumulated charge on the spacecraft
  long long np_current = 0, nplast = nop-1;
  while (np_current < nplast+1){
    if (x[np_current] > xbeg || x[np_current] < xend ||
      y[np_current] > ybeg || y[np_current] < yend ||
      z[np_current] > zbeg || z[np_current] < zend){
      // delete the particle and pack the particle array, the value of nplast changes
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));
      EMf->addQrem(q[np_current], ix, iy, iz, ns);
      del_pack(np_current,&nplast);

    } else {
      // particle is still in the domain, procede with the next particle
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);
}

/*! Delete the particles where Lambda>0.1 */
/*
double Particles3D::deleteParticlesLambda(Grid * grid, VirtualTopology3D * vct, Field* EMf){

  double ***Lam= asgArr3(double, grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getLambda());
double Lamp;

  long long np_current = 0;
  long long nplast     = nop-1;

  const double inv_dx = 1.0 / dx, inv_dy = 1.0 / dy, inv_dz = 1.0 / dz;

  while (np_current < nplast+1){

      const double ixd = floor((x[np_current] - dx/2.0 - xstart) * inv_dx);
      const double iyd = floor((y[np_current] - dy/2.0 - ystart) * inv_dy);
      const double izd = floor((z[np_current] - dz/2.0 - zstart) * inv_dz);
      int ix = 2 + int (ixd);
      int iy = 2 + int (iyd);
      int iz = 2 + int (izd);

      double xi[2], eta[2], zeta[2];


      // Difference along x

      xi  [0] = x[np_current] - grid->getXN(ix-1,iy  ,iz  );
      eta [0] = y[np_current] - grid->getYN(ix  ,iy-1,iz  );
      zeta[0] = z[np_current] - grid->getZN(ix  ,iy  ,iz-1);
      xi  [1] = grid->getXN(ix,iy,iz) - x[np_current];
      eta [1] = grid->getYN(ix,iy,iz) - y[np_current];
      zeta[1] = grid->getZN(ix,iy,iz) - z[np_current];

          const double weight000 = xi[0] * eta[0] * zeta[0] * invVOL;
          const double weight001 = xi[0] * eta[0] * zeta[1] * invVOL;
          const double weight010 = xi[0] * eta[1] * zeta[0] * invVOL;
          const double weight011 = xi[0] * eta[1] * zeta[1] * invVOL;
          const double weight100 = xi[1] * eta[0] * zeta[0] * invVOL;
          const double weight101 = xi[1] * eta[0] * zeta[1] * invVOL;
          const double weight110 = xi[1] * eta[1] * zeta[0] * invVOL;
          const double weight111 = xi[1] * eta[1] * zeta[1] * invVOL;


          Lamp = weight000 * (Lam[ix][iy][iz]             );
          Lamp += weight001 * (Lam[ix][iy][iz - 1]         );
          Lamp += weight010 * (Lam[ix][iy - 1][iz]         );
          Lamp += weight011 * (Lam[ix][iy - 1][iz - 1]     );
          Lamp += weight100 * (Lam[ix - 1][iy][iz]         );
          Lamp += weight101 * (Lam[ix - 1][iy][iz - 1]     );
          Lamp += weight110 * (Lam[ix - 1][iy - 1][iz]     );
          Lamp += weight111 * (Lam[ix - 1][iy - 1][iz - 1] );


    if ( Lamp > 0.5 ){
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);

      EMf->addQrem(q[np_current], ix, iy, iz, ns);

      del_pack(np_current,&nplast);

    } else {
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);
}
*/

/*! Delete the particles where Lambda>0.1 */
double Particles3D::deleteParticlesLambda(Grid * grid, VirtualTopology3D * vct, Field* EMf){


  long long np_current = 0;
  long long nplast     = nop-1;


  while (np_current < nplast+1){

      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));

    double Lamp = EMf->getLambda(grid, x[np_current], y[np_current], z[np_current]);
    //double Lamp = EMf->getLambda(ix,iy,iz);
    //if(Lamp>.1)
    //          cout << "Lamp= " <<Lamp << endl;

    if ( Lamp > 0.1 ){
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);

      EMf->addQrem(q[np_current], ix, iy, iz, ns);

      del_pack(np_current,&nplast);

    } else {
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);
}

/*! Delete the particles where Lambda>0.1 */
double Particles3D::deleteParticlesLambdaCell(Grid * grid, VirtualTopology3D * vct, Field* EMf){


  long long np_current = 0;
  long long nplast     = nop-1;


  while (np_current < nplast+1){

      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));

    //double Lamp = EMf->getLambda(grid, x[np_current], y[np_current], z[np_current]);
    double Lamp = EMf->getLambda(ix,iy,iz);
              //cout << Lamp << endl;

    if ( Lamp > 0.01 ){
      Q_removed += q[np_current];
      K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);

      EMf->addQrem(q[np_current], ix, iy, iz, ns);

      del_pack(np_current,&nplast);

    } else {
      np_current++;
    }
  }
  nop = nplast +1;
  return(Q_removed);
}

/*! Delete the particles where Lambda>0.1 */
void Particles3D::bounceParticlesLambda(Grid * grid, VirtualTopology3D * vct, Field* EMf, double xc, double yc, double zc){


  long long np_current = 0;
  long long nplast     = nop-1;
  double rp, rpx, rpy, rpz;
  double udotrp;

  while (np_current < nplast+1){

      int ix = 1 + int (floor((x[np_current] - xstart) / dx));
      int iy = 1 + int (floor((y[np_current] - ystart) / dy));
      int iz = 1 + int (floor((z[np_current] - zstart) / dz));
    double Lamp = EMf->getLambda(grid, x[np_current], y[np_current], z[np_current]);
    //cout << Lamp << endl;

    if ( Lamp > 0.1 ){

      rpx = x[np_current] - xc;
      rpy = y[np_current] - yc;
      rpz = z[np_current] - zc;
      rp = sqrt(pow(rpx,2.0)+ pow(rpy,2) + pow(rpz,2));
      rpx = rpx / rp;
      rpy = rpy / rp;
      rpz = rpz / rp;

      udotrp = rpx * u[np_current] + rpy * v[np_current] + rpz * w[np_current];

      if (udotrp < 0.0){
      u[np_current]  =  u[np_current] - 2* udotrp * rpx;
      v[np_current]  =  v[np_current] - 2* udotrp * rpy;
      w[np_current]  =  w[np_current] - 2* udotrp * rpz;
    }
    }

      np_current++;

  }
  nop = nplast +1;
  return;
}

/*! Bounce the particles right of xc, yc, zc */
void Particles3D::bounceParticlesPiston(Grid * grid, VirtualTopology3D * vct, Field* EMf, double xc, double yc, double zc, double piston_velocity){


  long long np_current = 0;
  long long nplast     = nop-1;
  double rp, rpx, rpy, rpz;
  double udotrp;

  while (np_current < nplast+1){


    if ( x[np_current]> xc ){

      x[np_current] = - x[np_current] + 2.0 * xc;
      u[np_current]  =  - piston_velocity - (u[np_current]);

    }

    if ( y[np_current]> yc ){

      y[np_current] = - y[np_current] + 2.0 * yc;
      v[np_current]  =  - piston_velocity - (v[np_current]);

    }

    if ( z[np_current]> zc ){

          z[np_current] = - z[np_current] + 2.0 * zc;
          w[np_current]  =  - piston_velocity - (w[np_current]);

        }

      np_current++;

  }
  nop = nplast +1;
  return;
}

/* Computes overalp of two intervals */
double Particles3D::interval_overlap(double xd0, double xd1, double xp0, double xp1, double& xstart_interval)
{
  double dx_inject;
  xstart_interval = max(xp0, xd0);
  double xend_interval = min(xp1,xd1);
  if(xstart_interval < xend_interval )
    dx_inject = xend_interval-xstart_interval;
  else
    dx_inject = 0.0;
  return(dx_inject);
}


/* Inject from a box, checking overal with the local processor */
int Particles3D::injector_rand_box(Grid* grid,VirtualTopology3D* vct, Field* EMf, Collective* col, double x_center_inject, double y_center_inject, double z_center_inject, double L_inject)
{
  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);
  double harvest;
  double prob, theta, sign;
  double r;
  int avail;
  long long store_nop=nop;
  long long counter=nop;

  //Vinj from the input file has hte number of particles to be injected
  //Ninj is the RHOinject from the input file
  double Iinj=Vinj;
  long long npinject=1;
  if (Iinj > 1)
    npinject = (int)floor(Iinj);

  double xstart_inject;
  double dx_inject = interval_overlap(x_center_inject-L_inject,x_center_inject+L_inject, xstart, xend, xstart_inject);
  double ystart_inject;
  double dy_inject = interval_overlap(y_center_inject-L_inject,y_center_inject+L_inject, ystart, yend, ystart_inject);
  double zstart_inject;
  double dz_inject = interval_overlap(z_center_inject-L_inject,z_center_inject+L_inject, zstart, zend, zstart_inject);

//  cout << xstart_inject  << "  " << ystart_inject << "   " << zstart_inject << endl;
  if (dx_inject * dy_inject * dz_inject > 0.0)
  {

//cout << dx_inject * dy_inject * dz_inject  << "  " << npinject << endl;

    for (int inject = 0; inject < npinject; inject++)
    {
      harvest =   rand()/(double)RAND_MAX ;
      x[nop] = xstart_inject+(harvest) * dx_inject;
      harvest =   rand()/(double)RAND_MAX ;
      y[nop] = ystart_inject+(harvest) * dy_inject;
      harvest =   rand()/(double)RAND_MAX ;
      z[nop] = zstart_inject+(harvest) * dz_inject;
      r = 1e-10+sqrt((x[nop]-Lx/2.0)*(x[nop]-Lx/2.0) +
          (y[nop]-Ly/2.0)*(y[nop]-Ly/2.0) +
          (z[nop]-Lz/2.0)*(z[nop]-Lz/2.0));

      q[nop] =  (qom/fabs(qom)) * rhoINJECT * dx_inject * dy_inject * dz_inject / npinject;
      // u
      harvest =   rand()/(double)RAND_MAX;
      prob  = sqrt(-2.0*log(1.0-.999999*harvest));
      harvest =   rand()/(double)RAND_MAX;
      theta = 2.0*M_PI*harvest;

      u[nop] = - v0_inj * (x[nop]-Lx/2.0)/r + uth_inj*prob*cos(theta);
      v[nop] = - v0_inj * (y[nop]-Ly/2.0)/r + vth_inj*prob*sin(theta);
      harvest =   rand()/(double)RAND_MAX;
      prob  = sqrt(-2.0*log(1.0-.999999*harvest));
      harvest =   rand()/(double)RAND_MAX;
      theta = 2.0*M_PI*harvest;
      w[nop] = - v0_inj * (z[nop]-Lz/2.0)/r + wth_inj*prob*cos(theta);;


      if (TrackParticleID) {
        partID[counter]   = npTracked;
        partRank[counter] = rank;
        npTracked++;
      }

      //printf("*** DEBUG: Added a particle at (x,y,z) = (%f,%f,%f) with (vx,vy,vz) = (%f,%f,%f)\n", x[nop], y[nop], z[nop], u[nop], v[nop], w[nop]);

      nop++;
//      cout << nop << endl;
    }

  }
    // move particles inside the sim box
    for (int i=store_nop; i < nop; i++){
      x[i] += u[i]*dt;
      y[i] += v[i]*dt;
      z[i] += w[i]*dt;
    }


    // ******************** //
    // COMMUNICATION
    // ******************* //
      avail = communicate(vct);
      if (avail < 0){
    cout <<"Cannot communicate! Failing!!!!\n";
    return(-1);
      }
      MPI_Barrier(MPI_COMM_WORLD);
//      cout << "Past barrier...\n";
      // communicate again if particles are not in the correct domain
      while(isMessagingDone(vct) >0){
      // COMMUNICATION
      avail = communicate(vct);

      if (avail < 0)
            return(-1);
      MPI_Barrier(MPI_COMM_WORLD);
    }


//  cout << "Communicated!!\n";

  return(0); // exit succcesfully (hopefully)

}


/* Inject from a box, checking overal with the local processor */
int Particles3D::injector_rand_box_mono(Grid* grid,VirtualTopology3D* vct, Field* EMf, Collective* col, double x_center_inject, double y_center_inject, double z_center_inject, double L_inject)
{
  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);
  double harvest;
  double prob, theta, sign;
  double r;
  int avail;
  long long store_nop=nop;
  long long counter=nop;

  //Vinj from the input file has hte number of particles to be injected
  //Ninj is the RHOinject from the input file
  double Iinj=Vinj;
  long long npinject=1;
  if (Iinj > 1)
    npinject = (int)floor(Iinj);

  double xstart_inject;
  double dx_inject = interval_overlap(x_center_inject-L_inject,x_center_inject+L_inject, xstart, xend, xstart_inject);
  double ystart_inject;
  double dy_inject = interval_overlap(y_center_inject-L_inject,y_center_inject+L_inject, ystart, yend, ystart_inject);
  double zstart_inject;
  double dz_inject = interval_overlap(z_center_inject-L_inject,z_center_inject+L_inject, zstart, zend, zstart_inject);

//  cout << xstart_inject  << "  " << ystart_inject << "   " << zstart_inject << endl;
  if (dx_inject * dy_inject * dz_inject > 0.0)
  {

//cout << dx_inject * dy_inject * dz_inject  << "  " << npinject << endl;

    for (int inject = 0; inject < npinject; inject++)
    {
      harvest =   rand()/(double)RAND_MAX ;
      x[nop] = xstart_inject+(harvest) * dx_inject;
      harvest =   rand()/(double)RAND_MAX ;
      y[nop] = ystart_inject+(harvest) * dy_inject;
      harvest =   rand()/(double)RAND_MAX ;
      z[nop] = zstart_inject+(harvest) * dz_inject;
      r = 1e-10+sqrt((x[nop]-Lx/2.0)*(x[nop]-Lx/2.0) +
          (y[nop]-Ly/2.0)*(y[nop]-Ly/2.0) +
          (z[nop]-Lz/2.0)*(z[nop]-Lz/2.0));

      q[nop] =  (qom/fabs(qom)) * rhoINJECT * dx_inject * dy_inject * dz_inject / npinject;
      // u
      harvest =   rand()/(double)RAND_MAX;
      theta = 2.0*M_PI*harvest;

      u[nop] = - v0_inj * (x[nop]-Lx/2.0)/r + uth_inj*cos(theta);
      v[nop] = - v0_inj * (y[nop]-Ly/2.0)/r + vth_inj*sin(theta);
      harvest =   rand()/(double)RAND_MAX;
      theta = 2.0*M_PI*harvest;
      w[nop] = - v0_inj * (z[nop]-Lz/2.0)/r + wth_inj*cos(theta);;


      if (TrackParticleID) {
        partID[counter]   = npTracked;
        partRank[counter] = rank;
        npTracked++;
      }

      //printf("*** DEBUG: Added a particle at (x,y,z) = (%f,%f,%f) with (vx,vy,vz) = (%f,%f,%f)\n", x[nop], y[nop], z[nop], u[nop], v[nop], w[nop]);

      nop++;
//      cout << nop << endl;
    }

  }
    // move particles inside the sim box
    for (int i=store_nop; i < nop; i++){
      x[i] += u[i]*dt;
      y[i] += v[i]*dt;
      z[i] += w[i]*dt;
    }


    // ******************** //
    // COMMUNICATION
    // ******************* //
      avail = communicate(vct);
      if (avail < 0){
    cout <<"Cannot communicate! Failing!!!!\n";
    return(-1);
      }
      MPI_Barrier(MPI_COMM_WORLD);
//      cout << "Past barrier...\n";
      // communicate again if particles are not in the correct domain
      while(isMessagingDone(vct) >0){
      // COMMUNICATION
      avail = communicate(vct);

      if (avail < 0)
            return(-1);
      MPI_Barrier(MPI_COMM_WORLD);
    }


//  cout << "Communicated!!\n";

  return(0); // exit succcesfully (hopefully)

}


/*
int Particles3D::injector_rand_box_mono(Grid* grid,VirtualTopology3D* vct, Field* EMf)
{
  double harvest;
  double prob, theta, sign, fi;
  int avail;
  long long store_nop=nop;
  long long counter=nop;

  //double Iinj=0.002;
  double Iinj=Vinj;
  long long npinject=1;
  if (Iinj > 1)
    npinject = (int)floor(Iinj);

  if (vct->getCartesian_rank() == 0){
      cout << "*** Injector Rand Box species " << ns << " ***" << NiterMover <<" INJECTING " << npinject << " particles per cell, each with a charge of " << (qom/fabs(qom))*(EMf->getRHOcs(1,1,1,ns)/npcel)*(1.0/grid->getInvVOLc(1,1,1)) << " C  ****" << endl;
        }


                  for (int i = 1; i < grid->getNXC() - 1; i++)
                    for (int j = 1; j < grid->getNYC() - 1; j++)
                      for (int k = 1; k < grid->getNZC() - 1; k++) {
      //if (nop > 10000) continue;
            for (long long inject = 0; inject < npinject; inject++)
            {
               double xp = grid->getXN(i, j, k) + dx*Drand48(seed);  
               double yp = grid->getYN(i, j, k) + dy*Drand48(seed);  
               double zp = grid->getZN(i, j, k) + dz*Drand48(seed);  
         if (xp< 10*dx) {
         //if (fabs(xp - x_center) < L_square && fabs(yp - y_center) < L_square && fabs(zp - z_center) < L_square) {
                              x[nop] = xp;
                              y[nop] = yp;
                              z[nop] = zp;
                              // q = charge
                              q[nop] = (qom / fabs(qom)) * (fabs(EMf->getRHOcs(i, j, k, ns)) / npcel) * (1.0 / grid->getInvVOLc(i,j,k));
                 
                              //nop
                              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
                              theta = 2.0 * M_PI * Drand48(seed);
                              u[nop] = u0 + uth * prob * cos(theta);
                              // v
                              v[nop] = v0 + vth * prob * sin(theta);
                              // w
                              prob = sqrt(-2.0 * log(1.0 - .999999 * Drand48(seed)));
                              theta = 2.0 * M_PI * Drand48(seed);
                              w[nop] = w0 + wth * prob * cos(theta);
                 
                              if (TrackParticleID)
                                ParticleID[nop] = nop * (unsigned long) pow(10.0, BirthRank[1]) + BirthRank[0];
                 
           nop++;
                           }
                         }
          }

  return(0); // exit succcesfully (hopefully)

}
*/

/*! Set the z coordintaes equal zero for cylindrical coordinates */
void Particles3D::fixZcylindrical()
{
  for (int i=0; i<nop; i++) {
    z[i] = 0;
  }
}

/*! Set to zero the corresponding components of the position of the particles for 1D and 2D cases */
void Particles3D::fixPosition()
{
  if (ndim == 1) {
    for (int i=0; i<nop; i++) {
      z[i] = 0;
      y[i] = 0;
    }
  } else if (ndim == 2) {
    for (int i=0; i<nop; i++) z[i] = 0;
  }
}


void Particles3D::setLagrangianFrame(bool mode) {
#pragma omp parallel for
  if (mode) { 
    for (long long rest = 0; rest < nop; rest++) {
      // Update the positions with the new velocity
      u[rest] -= u_bulk;
      v[rest] -= v_bulk;
      w[rest] -= w_bulk;
    }                            
  } else {
    for (long long rest = 0; rest < nop; rest++) {
      // Update the positions with the new velocity
      u[rest] += u_bulk;
      v[rest] += v_bulk;
      w[rest] += w_bulk;
    }                            
  }

}
int Particles3D::updateLagrangianFrame(VirtualTopology3D * vct) {
//
//#pragma omp parallel for
//#pragma simd                    // this just slows things down (why?)
//  for (long long rest = 0; rest < nop; rest++) {
//    double xp = x[rest];
//    double yp = y[rest];
//    double zp = z[rest];
//    double up = u[rest];
//    double vp = v[rest];
//    double wp = w[rest];
//    // Update the positions with the new velocity
//    xp = x[rest] + u_bulk * dt;
//    yp = y[rest] + v_bulk * dt;
//    zp = z[rest] + w_bulk * dt;
//
//    if (Cylindrical == 1) {
//       double gamma = atan2(zp,xp);
//       xp=xp*cos(gamma)+zp*sin(gamma);
//       zp=0.0;
//       double uprot=up*cos(gamma)+wp*sin(gamma);
//       wp=-up*sin(gamma)+wp*cos(gamma);
//       up=uprot;
// 
//       if (xp > Lx) {
//          xp = 2*Lx - xp;
//          up = -up;
//        }
//     }
//
//     x[rest] = xp;
//     y[rest] = yp;
//     z[rest] = zp;
//     u[rest] = up;
//     v[rest] = vp;
//     w[rest] = wp;
//  }                             // END OF ALL THE PARTICLES
//
//  // ********************//
//  // COMMUNICATION 
//  // *******************//
//  // timeTasks.start_communicate();
//  const int avail = communicate(vct);
//  if (avail < 0)
//    return (-1);
//  MPI_Barrier(MPI_COMM_WORLD);
//  // communicate again if particles are not in the correct domain
//  while (isMessagingDone(vct) > 0) {
//    // COMMUNICATION
//    const int avail = communicate(vct);
//    if (avail < 0)
//      return (-1);
//    MPI_Barrier(MPI_COMM_WORLD);
//  }
//  // timeTasks.addto_communicate();
//  
// 
  return (0);                   // exit succcesfully (hopefully) 
}

void Particles3D::tagParticles() {

  for (long long counter = 0; counter < nop; counter++) {
      partID[counter]   = npTracked;
      partRank[counter] = rank;
      npTracked++;
  }
}

/* Init the particles from a file with the IDs and a list of particles. 
 * This routine was specially created for the test particles 
 * IMPORTANT: allocation is done inside this routine
 * */

int Particles3D::initFromIDfile(int _ns, FilePartID *fileID, Particles3D* part, Collective * col, VirtualTopology3D * vct, Grid * grid) {
  
  ns = _ns;
  if (!col->getTrackParticleID(ns)) {
    if (vct->getCartesian_rank() == 0) {
      printf("WARNING Test particles: Specie %d cannot be generated from ID file, the specie %d has not tags\n", ns, ns);
    }
    return 0;
  }

  int  file_ns   = fileID->getNS();
  int* file_spec = fileID->getSpec();
  for (int i=0; i<file_ns; i++) {
    if (file_spec[i] == ns) {
      int np_f = fileID->getNP(i);
      long long np_p = part[ns].getNOP();
      allocate(true, ns, np_f, col, vct, grid);
      nop = 0;
      long long *tR_f = fileID->getTagR(i);
      long long *tP_f = fileID->getTagP(i);
      long long *tR_p = part[ns].getParticleRankall();
      long long *tP_p = part[ns].getParticleIDall();
      const double *x_p = part[ns].getXall();
      const double *y_p = part[ns].getYall();
      const double *z_p = part[ns].getZall();
      const double *u_p = part[ns].getUall();
      const double *v_p = part[ns].getVall();
      const double *w_p = part[ns].getWall();
      const double *q_p = part[ns].getQall();
      for (int j=0; j<np_f; j++) {
        for (int k=0; k<np_p; k++) {
          //printf("ns=%d nop=%6d tagR=%6d tagP=%6d pos=(%g %g %g) \n",ns, nop,tR_p[k], tP_p[k],  x[nop], y[nop], z[nop]);
          if (tR_f[j] == tR_p[k] && tP_f[j] == tP_p[k]) {
            x[nop] = x_p[k];
            y[nop] = y_p[k];
            z[nop] = z_p[k];
            u[nop] = u_p[k];
            v[nop] = v_p[k];
            w[nop] = w_p[k];
            q[nop] = q_p[k];
            partRank[nop] = tR_p[k];
            partID[nop]   = tP_p[k];
            nop++;
          }
        }
      }
printf("rank = %d [%d] nop=%d  np_f = %d\n",vct->getCartesian_rank(), ns, nop, np_f);
      break;
    }
  }
  return nop;
}

/* Routine to modify the particle velocity to obtain a given kinetic energy 
 * It is a recursive algorithm. In the first iteration only the particles for which
 * the correction is smaller than of its velocity/fac are fixed. In the next iteration
 * the threshold is reduce to 2% and so on. 
 * It only acts over np particles starting from np0
 */
void Particles3D::fixKineticEnergy(double Kref, double K, long long np0, long long np1, double fac)
{
  double tol = 1e-6;
  long np = np1 - np0;
  double DK = Kref - K;
  double DKp = DK/np;
  double res = 0;
  double VEL_MIN = 1e-15;
  double nK = 0;
  double KK = 0;
  if (fabs(nK - Kref)/Kref < tol) return;

  for (long i=np0; i<np1; i++) {
    double m = q[i]/qom;
    double vel2, vel, Td, v2_Td;
    double delta = (2.0*DKp)/(m*3.0);

    vel2 = u[i]*u[i];
    vel = sqrt(vel2);
    Td = delta + res;
    v2_Td = vel2 +Td;
    if (v2_Td > 0 && vel > VEL_MIN && vel2 > fabs(Td*fac)) {
      u[i] = (u[i]/fabs(u[i]))*sqrt(v2_Td);
 
      res = 0;
    } else res += delta;

    vel2 = v[i]*v[i];
    vel = sqrt(vel2);
    Td = delta + res;
    v2_Td = vel2 +Td;
    if (v2_Td > 0 && vel > VEL_MIN && vel2 > fabs(Td*fac)) {
      v[i] = (v[i]/fabs(v[i]))*sqrt(v2_Td);
      res = 0;
    } else res += delta;

    vel2 = w[i]*w[i];
    vel = sqrt(vel2);
    Td = delta + res;
    v2_Td = vel2 +Td;
    if (v2_Td > 0 && vel > VEL_MIN && vel2 > fabs(Td*fac)) {
      w[i] = (w[i]/fabs(w[i]))*sqrt(v2_Td);
      res = 0;
    } else res += delta;
    double k = 0.5*m*(u[i]*u[i] + v[i]*v[i] + w[i]*w[i]);
    nK += k;
  }

  DK = Kref - nK;
  DKp = DK/np;
  //printf("  NEW DK=%g (%g)   DKp=%g\n",DK, DK/Kref, DKp);
  if (fabs(nK - Kref)/Kref > tol) {
    if (fac < 1.0) return;
    fixKineticEnergy(Kref, nK, np0, np1, fac/2) ;
  }
}

/** Maxellian random velocity injector (sphere): Inject the charge (and number of particles) lost since last injection*/
int Particles3D::inject_maxwell_balance(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col, double &Qinj, double &Kinj, int &Ninj, double &facV){

  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);
  double FourPI = 4*M_PI;
  double L_square = col->getL_square_inj(ns);
  double x_center = col->getx_center_inj(ns);
  double y_center = col->gety_center_inj(ns);
  double z_center = col->getz_center_inj(ns);

  double qp;
  double l_uth, l_vth, l_wth;
  double l_u0, l_v0, l_w0;

  if (facV == -1) {   // Injection without control (Ninj != -1 guaranted)
    facV = 1.0;  
    l_uth = uth_inj;
    l_vth = vth_inj;
    l_wth = wth_inj;
    l_u0 = u0_inj;
    l_v0 = v0_inj;
    l_w0 = w0_inj;
    if (Qinj == 0) { // Same charge as in the initialization
      double volref;
      if (Cylindrical) volref = M_PI*dy*dx*dx;
      else volref = dx*dy*dz;
      qp  = (qom / fabs(qom)) * fabs(rhoINIT/(npcel*FourPI)) * volref;
    } else {  
      qp = Qinj/Ninj;
    }
  } else {
    l_uth = uth;
    l_vth = vth;
    l_wth = wth;
    l_u0 = u0;
    l_v0 = v0;
    l_w0 = w0;
    if (Ninj <= 100 or Kinj <= 0 or Qinj/qom < 0) {
      Ninj = 0;
      Qinj = 0.0;
      Kinj = 0.0;
      facV = 0;
      return nop;
    }

    if (rank == 0) printf("Perfectly balanced injection (maxwellian). Species %d \n\tApproximately %d particles (Q = %13.6e, K = %13.6e)\n",ns, Ninj, Qinj, Kinj);

    // Number of particles to inject
    qp = Qinj/Ninj;
    double K0 = 0.5*(qp/qom)*(uth*uth + vth*vth + wth*wth);
    facV = sqrt(Kinj/K0);
    if (facV > 3.0) facV = 3.0;
  }

  double At,As;
  if (col->getCase() == "PicketFence") { // Cylinder in the y direction
    if (Cylindrical) {
      At = Lx*Ly;
      As = Ly*(L_square);
    } else {    
      At = Lx*Ly*Lz;
      As = M_PI*pow(L_square/2.0, 2)*Ly;
    }
  } else { // Sphere
    if (Cylindrical) {
      At = Lx*Ly;
      As = M_PI*pow(L_square/2.0, 2)/2.0;
    } else {    
      At  = Lx*Ly*Lz;
      As = (4.0/3.0)*M_PI*pow(L_square/2.0, 3);
    }
  }
  int npl = Ninj*(At/As)/vct->getNprocs();

  double xStart = grid->getXstart();
  double xEnd   = grid->getXend();
  double yStart = grid->getYstart();
  double yEnd   = grid->getYend();
  double zStart = grid->getZstart();
  double zEnd   = grid->getZend();

  long long counter=nop;

  Qinj = 0;
  Kinj = 0;
  Ninj = 0;

  double harvest;
  double prob, theta, sign;
  for (int i=0; i < npl; i++){
    x[counter] = xStart + (xEnd - xStart)*drand48();
    y[counter] = yStart + (yEnd - yStart)*drand48();
    z[counter] = zStart + (zEnd - zStart)*drand48();
    double dstx = x[counter] - x_center;
    double dsty = y[counter] - y_center;
    double dstz = z[counter] - z_center;
    double dst;
    if (col->getCase() == "PicketFence") { // Cylinder in the y direction
      if (Cylindrical) dst = sqrt(dstx*dstx);
      else             dst = sqrt(dstx*dstx + dstz*dstz);
    } else {
      if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
      else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
    }
    if (dst < L_square/2) {
      if (ndim == 1) {
         z[counter] = 0; y[counter] = 0;
      } else if (ndim == 2) {
         z[counter] = 0;
      }
      q[counter] =  qp;
      // u
      harvest =   rand()/(double)RAND_MAX;
      prob  = sqrt(-2.0*log(1.0-.999999*harvest));
      harvest =   rand()/(double)RAND_MAX;
      theta = 2.0*M_PI*harvest;
      u[counter] = facV*(l_u0 + l_uth*prob*cos(theta));
      // v
      v[counter] = facV*(l_v0 + l_vth*prob*sin(theta));
      // w
      harvest =   rand()/(double)RAND_MAX;
      prob  = sqrt(-2.0*log(1.0-.999999*harvest));
      harvest =   rand()/(double)RAND_MAX;
      theta = 2.0*M_PI*harvest;
      w[counter] = facV*(l_w0 + l_wth*prob*cos(theta));
      if (TrackParticleID) {
        partID[counter]   = npTracked;
        partRank[counter] = rank;
        npTracked++;
      }
      Ninj++;
      Qinj+= q[counter];
      Kinj+= 0.5*(q[counter]/qom)*(u[counter]*u[counter] + v[counter]*v[counter] + w[counter]*w[counter]);
      counter++ ;
    }
  }
  double totQinj, totKinj;
  int totNinj;
  MPI_Allreduce(&Ninj, &totNinj, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&Qinj, &totQinj, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&Kinj, &totKinj, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  Qinj = totQinj;
  Ninj = totNinj;
  Kinj = totKinj;

  nop = counter;
  return nop;
}

/** Maxellian random velocity injector (sphere): Inject the charge (and number of particles) lost since last injection*/
int Particles3D::inject_mono_balance(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col, double &Qinj, double &Kinj, int &Ninj, double &facV){

  double FourPI = 4*M_PI;
  double uth_inj = col->getUth_inj(ns);
  double vth_inj = col->getVth_inj(ns);
  double wth_inj = col->getWth_inj(ns);
  double u0_inj = col->getU0_inj(ns);
  double v0_inj = col->getV0_inj(ns);
  double w0_inj = col->getW0_inj(ns);

  double L_square = col->getL_square_inj(ns);
  double x_center = col->getx_center_inj(ns);
  double y_center = col->gety_center_inj(ns);
  double z_center = col->getz_center_inj(ns);

  double qp;
  double l_uth, l_vth, l_wth;
  double l_u0, l_v0, l_w0;

  if (facV == -1) {   // Injection without control (Ninj != -1 guaranted)
    facV = 1.0;  
    l_uth = uth_inj;
    l_vth = vth_inj;
    l_wth = wth_inj;
    l_u0 = u0_inj;
    l_v0 = v0_inj;
    l_w0 = w0_inj;
    if (Qinj == 0) { // Same charge as in the initialization
      double volref;
      if (Cylindrical) volref = M_PI*dy*dx*dx;
      else volref = dx*dy*dz;
      qp  = (qom / fabs(qom)) * fabs(rhoINIT/(npcel*FourPI)) * volref;
    } else {  
      qp = Qinj/Ninj;
    }
  } else {
    l_uth = uth;
    l_vth = vth;
    l_wth = wth;
    l_u0 = u0;
    l_v0 = v0;
    l_w0 = w0;
    if (Ninj <= 100 or Kinj <= 0 or Qinj/qom < 0) {
      Ninj = 0;
      Qinj = 0.0;
      Kinj = 0.0;
      facV = 0;
      return nop;
    }

    if (rank == 0) printf("Perfectly balanced injection (monoenergetic). Species %d \n\tApproximately %d particles (Q = %13.6e, K = %13.6e)\n",ns, Ninj, Qinj, Kinj);

    // Number of particles to inject
    qp = Qinj/Ninj;
    double K0 = 0.5*(qp/qom)*(uth*uth + vth*vth + wth*wth);
    facV = sqrt(Kinj/K0);
    if (facV > 3.0) facV = 3.0;
  }

  double At, As;
  if (col->getCase() == "PicketFence") { // Cylinder in the y direction
    if (Cylindrical) {
      At = Lx*Ly;
      As = Ly*(L_square);
    } else {    
      At = Lx*Ly*Lz;
      As = M_PI*pow(L_square/2.0, 2)*Ly;
    }
  } else { // Sphere
    if (Cylindrical) {
      At = Lx*Ly;
      As = M_PI*pow(L_square/2.0, 2)/2.0;
    } else {    
      At  = Lx*Ly*Lz;
      As = (4.0/3.0)*M_PI*pow(L_square/2.0, 3);
    }
  }
  int npl = Ninj*(At/As)/vct->getNprocs();

  double xStart = grid->getXstart();
  double xEnd   = grid->getXend();
  double yStart = grid->getYstart();
  double yEnd   = grid->getYend();
  double zStart = grid->getZstart();
  double zEnd   = grid->getZend();

  long long counter=nop;

  Qinj = 0;
  Kinj = 0;
  Ninj = 0;

  double harvest;
  double prob, theta, sign, mu;
  for (int i=0; i < npl; i++){
    x[counter] = xStart + (xEnd - xStart)*drand48();
    y[counter] = yStart + (yEnd - yStart)*drand48();
    z[counter] = zStart + (zEnd - zStart)*drand48();
    double dstx = x[counter] - x_center;
    double dsty = y[counter] - y_center;
    double dstz = z[counter] - z_center;
    double dst;
    if (col->getCase() == "PicketFence") { // Cylinder in the y direction
      if (Cylindrical) dst = sqrt(dstx*dstx);
      else             dst = sqrt(dstx*dstx + dstz*dstz);
    } else {
      if (Cylindrical) dst = sqrt(dstx*dstx + dsty*dsty);
      else             dst = sqrt(dstx*dstx + dsty*dsty + dstz*dstz);
    }
    if (dst < L_square/2) {
      if (ndim == 1) {
         z[counter] = 0; y[counter] = 0;
      } else if (ndim == 2) {
         z[counter] = 0;
      }
      q[counter] =  qp;
      // Isotropic injection requires to generate the cosine of the azimutal anglee (=mu)
      // uniformly between -1 and 1 and then computing the sin of the azimuth form the
      // condition sin^2+cos^1=
      // Next the longitudinal angle is generated between 0 and 2 pi.

      harvest =   rand()/(double)RAND_MAX;
      mu= harvest*2.0-1.0;

      harvest =   rand()/(double)RAND_MAX;
      theta = 2.0*M_PI*harvest;

      // u
      u[counter] = facV*(l_u0 + l_uth*sqrt(1.0-mu*mu)*cos(theta));
      // v
      v[counter] = facV*(l_v0 + l_vth*sqrt(1.0-mu*mu)*sin(theta));
      // w
      w[counter] = facV*(l_w0 + l_wth*mu);

      if (TrackParticleID) {
        partID[counter]   = npTracked;
        partRank[counter] = rank;
        npTracked++;
      }
      Ninj++;
      Qinj+= q[counter];
      Kinj+= 0.5*(q[counter]/qom)*(u[counter]*u[counter] + v[counter]*v[counter] + w[counter]*w[counter]);
      counter++ ;
    }
  }

  double totQinj, totKinj;
  int totNinj;
  MPI_Allreduce(&Ninj, &totNinj, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&Qinj, &totQinj, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&Kinj, &totKinj, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  Qinj = totQinj;
  Ninj = totNinj;
  Kinj = totKinj;

  nop = counter;
  return nop;

}

/*! Delete a percentage of the particles which cross the wall of a cylinder of radius R and centered at x_center, z_center.
 * The cylinder axis is parallel to the y axis  
 */
double Particles3D::deleteParticlesCrossCylinderProb(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col)
{

  int nG = col->getNumPotGrids();
  for (int g=0; g<nG; g++) {

    double R = col->getPotGridRadius(g);
    double prob = col->getPotGridProbDel(g);
    int t_np = 0;
    int t_npr = 0;
    long long np_current = 0, nplast = nop-1;
    while (np_current < nplast+1){
      double r1 = sqrt(pow(x[np_current] - u[np_current]*dt - x_center,2) + pow(z[np_current] - w[np_current]*dt - z_center,2));
      double r2 = sqrt(pow(x[np_current] - x_center,2) + pow(z[np_current] - z_center,2));
      if ( ((r1 > R and r2 < R) or (r1 < R and r2 > R)) and (prob > drand48()) ){
        Q_removed += q[np_current];
        K_removed += .5 * (q[np_current] / qom) * (u[np_current]*u[np_current] + v[np_current]*v[np_current] + w[np_current]*w[np_current]);
        int ix = 1 + int (floor((x[np_current] - xstart) / dx));
        int iy = 1 + int (floor((y[np_current] - ystart) / dy));
        int iz = 1 + int (floor((z[np_current] - zstart) / dz));
        EMf->addQrem(q[np_current], ix, iy, iz, ns);
        del_pack(np_current,&nplast);
      } else {
        // particle is still in the domain, procede with the next particle
        np_current++;
      }
    }
    nop = nplast +1;

  }
  return(Q_removed);

}

