/***************************************************************************
  Collective.h  -  Stefano Markidis, Giovanni Lapenta
  -------------------------------------------------------------------------- */


/*! Collective properties. Input physical parameters for the simulation.  Use ConfigFile to parse the input file @date Wed Jun 8 2011 @par Copyright: (C) 2011 K.U. LEUVEN @author Pierre Henri, Stefano Markidis @version 1.0 */

#ifndef Collective_H
#define Collective_H

#include <math.h>
#include <iostream>
#include <fstream>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include "ConfigFile.h"
#include "input_array.h"
#include "hdf5.h"
#include "mpi.h"
#include "Alloc.h"

#ifdef BATSRUS
#include "InterfaceFluid.h"
#endif

using std::cout;
using std::endl;
using std::ofstream;
using namespace std;

class Collective
#ifdef BATSRUS
: public InterfaceFluid
#endif
  {
  public:
    /*! constructor: initialize physical parameters with values */
    Collective(int argc, char **argv);
    /*! destructor */
    ~Collective();
    /*! read input file */
    void ReadInput(string inputfile);
    /*! read the restart input file from HDF5 */
    int ReadRestart(string inputfile);
    /*! read ASCII time series with prescribed format */
    void ReadTimeHistory();
    /*! Print physical parameters */
    void Print();
    /*! save setting in a file */
    void save();
    /*! get the physical space dimensions */
    int getDim();
    /*! Get length of the system - direction X */
    double getLx();
    /*! Get length of the system - direction Y */
    double getLy();
    /*! Get length of the system - direction Z */
    double getLz();
    /*! Get object center - direction X */
    double getx_center();
    /*! Get object center - direction Y */
    double gety_center();
    /*! Get object center - direction Z */
    double getz_center();
    /*! Get object size - cubic box */
    double getL_square();
    /*! Get object center for injection - direction X */
    double getx_center_inj(int ind);
    double getx_center_inj2(int ind);
    /*! Get object center for injection - direction Y */
    double gety_center_inj(int ind);
    double gety_center_inj2(int ind);
    /*! Get object center for injection - direction Z */
    double getz_center_inj(int ind);
    double getz_center_inj2(int ind);
    /*! Get object size for injection - cubic box */
    double getL_square_inj(int ind);
    double getL_square_inj2(int ind);
    /** getgeometry coild - Coil Diameter */
    double getcoilD();
    /** getgeometry coild - Coil Spacing */
    double getcoilSpacing();
    /** getgeometry coild - Coil thickness */
    double getcoilThickness();
    /** Get cylindrical coordinates */
    int getCylindrical();
    /** Get lagrangian reference frame */
    int getLagrangian();
    /** Get the bulk velocity */
    double getUbulk();
    double getVbulk();
    double getWbulk();
    /** Get  Object inerted **/
    string getInnerObject();
    /** Gravity as external force */
    bool getGravity();

    void setx_center(double val) {x_center=val;};
    void sety_center(double val) {y_center=val;};
    void setz_center(double val) {z_center=val;};

    void setDt(double val) {dt = val;};
    void set_itshift(double val) {itshift = val;};
    int  get_itshift() {return itshift;};
    void set_injcycle(double val) {injcycle = val;};
    int  get_injcycle() {return injcycle;};

    /*! Get the number of cells - direction X */
    int getNxc();
    /*! Get the number of cells - direction Y */
    int getNyc();
    /*! Get the number of cells - direction Z */
    int getNzc();

    int  getXLEN()      {return (XLEN);};
    int  getYLEN()      {return (YLEN);};
    int  getZLEN()      {return (ZLEN);};

    bool getPERIODICX() {return (PERIODICX);};
    bool getPERIODICY() {return (PERIODICY);};
    bool getPERIODICZ() {return (PERIODICZ);};

    /*! Get the grid spacing - direction X */
    double getDx();
    /*! Get the grid spacing - direction Y */
    double getDy();
    /*! Get the grid spacing - direction Z */
    double getDz();
    /*! get the light speed */
    double getC();
    /*! get the time step */
    double getDt();
    /*! get the decentering parameter */
    double getTh();
    /*! get the Smoothing value */
    double getSmooth();
    /*! get the Smoothing type */
    string getSmoothType();
    /*! get the Smoothing cycle */
    int getSmoothCycle();
    int getNvolte();
    /*! get the number of time cycles */
    int getNcycles();
    /*! get the  cycles  to stop injection*/
    int getCycleStopInject();
    /*! get the number of species */
    int getNs();
    /*! get the number of particles for different species */
    long getNp(int nspecies);
    /*! get the number of particles per cell */
    int getNpcel(int nspecies);
    /*! get the number of particles per cell - direction X */
    int getNpcelx(int nspecies);
    /*! get the number of particles per cell - direction Y */
    int getNpcely(int nspecies);
    /*! get the number of particles per cell - direction Z */
    int getNpcelz(int nspecies);
    /*! get the number of particles per cell for injection- direction X */
    int getNpcelx_inj(int nspecies);
    /*! get the number of particles per cell for injection- direction Y */
    int getNpcely_inj(int nspecies);
    /*! get the number of particles per cell for injection- direction Z */
    int getNpcelz_inj(int nspecies);
    /*! get maximum number of particles for different species */
    long getNpMax(int nspecies);
    /*! NpMax/Np is the ratio between the maximum number of particles allowed on a processor and the number of particles */
    double getNpMaxNpRatio();
    /*! get charge to mass ratio for different species */
    double getQOM(int nspecies);
    /*! get background charge for GEM challenge */
    double getRHOinit(int nspecies);
    /*! get rho injection */
    double getRHOinject(int nspecies);
    /*! get thermal velocity - X direction */
    double getUth(int nspecies);
    /*! get thermal velocity - Y direction */
    double getVth(int nspecies);
    /*! get thermal velocity - Z direction */
    double getWth(int nspecies);
    /*! get Drift velocity - Direction X */
    double getU0(int nspecies);
    /*! get Drift velocity - Direction Y */
    double getV0(int nspecies);
    /*! get Drift velocity - Direction Z */
    double getW0(int nspecies);

    /*! get Second Drift velocity - Direction X */
    double getU1(int nspecies);
    /*! get Second Drift velocity - Direction Y */
    double getV1(int nspecies);
    /*! get Second Drift velocity - Direction Z */
    double getW1(int nspecies);
    /*! get Second thermal velocity - X direction */
    double getUth1(int nspecies);
    /*! get Second thermal velocity - Y direction */
    double getVth1(int nspecies);
    /*! get Second thermal velocity - Z direction */
    double getWth1(int nspecies);

    /*! get thermal velocity for injection- X direction */
    double getUth_inj(int nspecies);
    /*! get thermal velocity for injection- Y direction */
    double getVth_inj(int nspecies);
    /*! get thermal velocity for injection- Z direction */
    double getWth_inj(int nspecies);
    /*! get Drift velocity for injection- Direction X */
    double getU0_inj(int nspecies);
    double getU0_inj2(int nspecies);
    /*! get Drift velocity for injection- Direction Y */
    double getV0_inj(int nspecies);
    double getV0_inj2(int nspecies);
    /*! get Drift velocity for injection- Direction Z */
    double getW0_inj(int nspecies);
    double getW0_inj2(int nspecies);
    /*! get the number of particles to inejct (different from npcel_inj)*/
    int getNP_inj(int species);
    /*! get the charge to inejct */
    double getQP_inj(int species);

    int getTP_Ns();
    /*! Test particles: get the number of particles for different species */
    long getTP_Np(int nspecies);
    /*! Test particles: get the number of particles per cell */
    int getTP_Npcel(int nspecies);
    /*! Test particles: get the number of particles per cell - direction X */
    int getTP_Npcelx(int nspecies);
    /*! Test particles: get the number of particles per cell - direction Y */
    int getTP_Npcely(int nspecies);
    /*! Test particles: get the number of particles per cell - direction Z */
    int getTP_Npcelz(int nspecies);
    /*! Test particles: get maximum number of particles for different species */
    long getTP_NpMax(int nspecies);
    /*! Test particles: get charge to mass ratio for different species */
    double getTP_QOM(int nspecies);
    /*! Test particles: get background charge for GEM challenge */
    double getTP_RHOinit(int nspecies);
    /*! Test particles: get thermal velocity - X direction */
    double getTP_Uth(int nspecies);
    /*! Test particles: get thermal velocity - Y direction */
    double getTP_Vth(int nspecies);
    /*! Test particles: get thermal velocity - Z direction */
    double getTP_Wth(int nspecies);
    /*! Test particles: get Drift velocity - Direction X */
    double getTP_U0(int nspecies);
    /*! Test particles: get Drift velocity - Direction Y */
    double getTP_V0(int nspecies);
    /*! Test particles: get Drift velocity - Direction Z */
    double getTP_W0(int nspecies);
    /*! Test particles: Get object center - direction X */
    double getTP_x_center(int is);
    /*! Test particles: Get object center - direction Y */
    double getTP_y_center(int is);
    /*! Test particles: Get object center - direction Z */
    double getTP_z_center(int is);
    /*! Test particles: Get object size - cubic box */
    double getTP_L_square(int is);

    /*! get the boolean value for TrackParticleID */
    bool getTrackParticleID(int nspecies);
    /*! get SaveDirName */
    string getSaveDirName();
    /*! get last_cycle */
    int getLast_cycle();
    /*! get RestartDirName */
    string getRestartDirName();
    /*! get current_cycle */
    int getCurrent_cycle();
    /*! get current_cycle */
    void setCurrent_cycle(int cycle);

    /*! get Case type */
    string getCase();
    /*! get Scheme */
    string getScheme();
    /*! get particle initialization type */
    string getPartInit();
    /*! get particle injection type */
    string getPartInj();
    /*! get output writing method */
    string getWriteMethod();
    /*! get simulation name */
    string getSimName();
    /*! get probes file name */
    string getProbesFile();
    /*! get poisson correction flag */
    string getPoissonCorrection();
    /*! get poisson correction frequency */
    int  getPoissonFreq();
    /*! get poisson correction flag for averaging in time*/
    double getPoissonMArho();
    double getPoissonMAdiv();
    double getPoissonMAres();
    bool getChargeConserving();
    /*! Gauss's law particle-position correction (Chen & Toth 2019, Sec. 2.3.2): [ no | global ] */
    string getGaussCorrection();
    /*! partial-correction factor epsilon of eq. (45) */
    double getGaussEpsilon();
    /*! time-interpolation coefficient gamma of eq. (38) */
    double getGaussGamma();
    /*! maximum displacement per direction, in cell units (Sec. 2.3.4) */
    double getGaussMaxShift();
    /*! Gauss's law residual diagnostic: 0 = off, N > 0 = rms every cycle, maps every N cycles */
    int getGaussDiagnostic();
    bool getSymmetricParticles();
    /*! get test ID file name */
    string getTestIDfile();
    /*! get sameKineticEnergy */
    string getSameKineticEnergy();

    /*! get initial solution flag */
    bool getSolInit();
    /*! get static fields flag */
    bool getStaticField();

    /** Gravity as external force field marked by E_ext in the input file */
    bool Gravity;

    /*! get Boundary Condition Particles: FaceXright */
    int getBcPfaceXright();
    /*! get Boundary Condition Particles: FaceXleft */
    int getBcPfaceXleft();
    /*! get Boundary Condition Particles: FaceYright */
    int getBcPfaceYright();
    /*! get Boundary Condition Particles: FaceYleft */
    int getBcPfaceYleft();
    /*! get Boundary Condition Particles: FaceYright */
    int getBcPfaceZright();
    /*! get Boundary Condition Particles: FaceYleft */
    int getBcPfaceZleft();

    /*! get Boundary Condition Electrostatic Potential: FaceXright */
    int getBcPHIfaceXright();
    /*! get Boundary Condition Electrostatic Potential:FaceXleft */
    int getBcPHIfaceXleft();
    /*! get Boundary Condition Electrostatic Potential:FaceYright */
    int getBcPHIfaceYright();
    /*! get Boundary Condition Electrostatic Potential:FaceYleft */
    int getBcPHIfaceYleft();
    /*! get Boundary Condition Electrostatic Potential:FaceYright */
    int getBcPHIfaceZright();
    /*! get Boundary Condition Electrostatic Potential:FaceYleft */
    int getBcPHIfaceZleft();

    /*! get Boundary ConditionElectric Field: FaceXright */
    int getBcEMfaceXright();
    /*! get Boundary Condition Electric Field: FaceXleft */
    int getBcEMfaceXleft();
    /*! get Boundary Condition Electric Field: FaceYright */
    int getBcEMfaceYright();
    /*! get Boundary Condition Electric Field: FaceYleft */
    int getBcEMfaceYleft();
    /*! get Boundary Condition Electric Field: FaceZright */
    int getBcEMfaceZright();
    /*! get Boundary Condition Electric Field: FaceZleft */
    int getBcEMfaceZleft();

    /*! get RESTART */
    int getRestart_status();

    /*! get the sheet thickness */
    double getDelta();
    int  getDeltaBCtype();
    /*! get the amplitude of the magnetic field along x */
    double getB0x();
    /*! get the amplitude of the magnetic field along y */
    double getB0y();
    /*! get the amplitude of the magnetic field along z */
    double getB0z();
    /*! get the amplitude of the magnetic field 1 along x */
    double getB1x();
    /*! get the amplitude of the magnetic field 1 along y */
    double getB1y();
    /*! get the amplitude of the magnetic field 1 along z */
    double getB1z();
    /*! get the amplitude of the external magnetic field along x */
    double getB0x_ext();
    /*! get the amplitude of the external magnetic field along y */
    double getB0y_ext();
    /*! get the amplitude of the external magnetic field along z */
    double getB0z_ext();
    /*! get the amplitude of the electric field along x */
    double getE0x();
    /*! get the amplitude of the electric field along y */
    double getE0y();
    /*! get the amplitude of the electric field along z */
    double getE0z();
    /*! get the amplitude of the external electric field along x */
    double getE0x_ext();
    /*! get the amplitude of the external electric field along y */
    double getE0y_ext();
    /*! get the amplitude of the external electric field along z */
    double getE0z_ext();

    /*! get the time scale for field forcing */
    double getTimeScale();
    /*! Time interpolation */
    double *& getTimes(double time);
    /*! Name of Time Series File */
    string getTimeFile();
    /*! get the boolean value for verbose results */
    bool getVerbose();

    /*! Get number of custom parameters */
    int getNparam();
    /*! Return custom parameter */
    double getInputParam(int in);

    /*! get the velocity of injection of the plasma from the wall */
    double getVinj(int is);

    /*! get the converging tolerance for CG solver */
    double getCGtol();
    /*! get the converging tolerance for GMRES solver (Maxwell equations) */
    double getGMREStol();
    /*! get the converging tolerance for GMRES solver (Poisson equation) */
    double getPOISStol();
    /*! get the numbers of iteration for GMRES Solver */
    int getNiterGMRES();
    /*! get the numbers of iteration for the PC mover */
    int getNiterMover();
    /*! get the CFL particle limiter */
    bool getCFL_Particle();

    /*! condition to save heat flux tensor*/
    bool getSaveHeatFluxTensor();
    /*! output of fields */
    int getFieldOutputCycle();
    /*! burst output window */
    int getBurstOutput();
    /*! output of particles */
    int getParticlesOutputCycle();
    /*! output of downsampled particles */
    int getParticlesDownsampleOutputCycle();
    /*! particle downsampling factor */
    int getParticlesDownsampleFactor();
    /*! particle distribution output cycle */
    int getDistOutputCycle();
    /*! particle distribution nbins */
    int getDistNbins();
    /*! particle distribution min vel */
    double getDistMinVel();
    /*! particle distribution max vel */
    double getDistMaxVel();
    /*! VDF output cycle (0 = off) */
    int getVDFOutputCycle();
    /*! output of test particles */
    int getTestParticlesOutputCycle();
    /*! output of restart */
    int getRestartOutputCycle();
    /*! output of diagnostics */
    int getDiagnosticsOutputCycle();
    /*! output of virtual probes */
    int getVirtualProbesOutputCycle();

    /*! Boundary condition selection for BCFace for the electric field components */
    int bcEx[6], bcEy[6], bcEz[6];
    /*! Boundary condition selection for BCFace for the magnetic field components */
    int bcBx[6], bcBy[6], bcBz[6];

    /*! get initfile */
    string getinitfile();

    int getNdim() { return ndim;}

    int getZeroCurrent();

	  double getMemPartGb();

    string getLambdaDamping();
    string getLambdaRemoval();
    string getLambdaField();
    string getLambdaRepopulator();
    double getFac_maxNP();
    double getFac_injNP();

    double getPotWell_rmin();
    double getPotWell_rmax();
    double getPotWell_depth();

    int getNumPotGrids();
    double getPotGridRadius(int g);
    double getPotGridProbDel(int g);
    double getPotGridPot(int g);

    double getLangdonCorrection();
    string getRemoveDivE();
    bool getCurlCurl();
    bool getExactMM();
    bool getSecondInjector();
    bool getAddExternalCurlB();
    bool getAddExternalCurlE();
    bool getEnergyConservingSmoothing();
    bool getRelativistic();
    string getRelativisticPusher();
    int getDistrSpec(int i);
    double getK_Kappa(int i);




  private:
    /*! inputfile */
    string inputfile;
    /*! Restart HDF5 file */
    string initfile;
    /*! light speed */
    double c;
    /*! 4 pi */
    double fourpi;
    /*! time step */
    double dt;
    /*! decentering parameter */
    double th;
    /*! Smoothing value */
    double Smooth;
    int Nvolte;
    /*! Smoothing type */
    string SmoothType;
    /*! Smoothing cycle */
    int SmoothCycle;
    /*! number of time cycles */
    int ncycles;
    /*! physical space dimensions */
    int dim;
    /*! simulation box length - X direction */
    double Lx;
    /*! simulation box length - Y direction */
    double Ly;
    /*! simulation box length - Z direction */
    double Lz;
    /*! object center - X direction */
    double x_center;
    /*! object center - Y direction */
    double y_center;
    /*! object center - Z direction */
    double z_center;
    /*! object size - assuming a cubic box */
    double L_square;
    /*! object size - assuming a cubic box */
    double *L_square_inj;
    double *L_square_inj2;
    /*! object center - X direction */
    double *x_center_inj;
    double *x_center_inj2;
    /*! object center - Y direction */
    double *y_center_inj;
    double *y_center_inj2;
    /*! object center - Z direction */
    double *z_center_inj;
    double *z_center_inj2;
    /** geometry coil - Coil Diameter */
    double coilD;
    /** geometry coil - Coil Spacing */
    double coilSpacing;
    /** geometry coil - Coil Thickness */
    double coilThickness;
    /*! number of cells - X direction */
    int nxc;
    /*! number of cells - Y direction */
    int nyc;
    /*! number of cells - Z direction */
    int nzc;
    /*! grid spacing - X direction */
    double dx;
    /*! grid spacing - Y direction */
    double dy;
    /*! grid spacing - Z direction */
    double dz;

    int XLEN;          /*! Number of subdomains in the X direction */
    int YLEN;          /*! Number of subdomains in the Y direction */
    int ZLEN;          /*! Number of subdomains in the Z direction */
    bool PERIODICX;    /*! Periodicity in the X direction */
    bool PERIODICY;    /*! Periodicity in the Y direction */
    bool PERIODICZ;    /*! Periodicity in the Z direction */

    /*! number of species */
    int ns;
    /*! number of particles per cell */
    int *npcel;
    /*! number of particles per cell - X direction */
    int *npcelx, *npcelx_inj;
    /*! number of particles per cell - Y direction */
    int *npcely, *npcely_inj;
    /*! number of particles per cell - Z direction */
    int *npcelz, *npcelz_inj;
    /*! number of particles array for different species */
    long *np;
    /*! maximum number of particles array for different species */
    long *npMax;
    /*! max number of particles */
    double NpMaxNpRatio;
    /*! charge to mass ratio array for different species */
    double *qom;
    /*! charge to mass ratio array for different species */
    double *rhoINIT;
    /*! density of injection */
    double *rhoINJECT;
    /*! thermal velocity - Direction X */
    double *uth;
    /*! thermal velocity - Direction Y */
    double *vth;
    /*! thermal velocity - Direction Z */
    double *wth;
    /*! Drift velocity - Direction X */
    double *u0;
    /*! Drift velocity - Direction Y */
    double *v0;
    /*! Drift velocity - Direction Z */
    double *w0;
    /*! Second Drift velocity - Direction X */
    double *u1;
    /*! Second Drift velocity - Direction Y */
    double *v1;
    /*! Second Drift velocity - Direction Z */
    double *w1;
    /*! Second thermal velocity - Direction X */
    double *uth1;
    /*! Second thermal velocity - Direction Y */
    double *vth1;
    /*! Second thermal velocity - Direction Z */
    double *wth1;
    /*! Number of custom parameters */
    int nparam;
    /*! Array of custom paramters */
    double *input_param;

    /*! thermal velocity for injection- Direction X */
    double *uth_inj;
    /*! thermal velocity for injection- Direction Y */
    double *vth_inj;
    /*! thermal velocity for injection- Direction Z */
    double *wth_inj;
    /*! Drift velocity for injection- Direction X */
    double *u0_inj;
    double *u0_inj2;
    /*! Drift velocity for injection- Direction Y */
    double *v0_inj;
    double *v0_inj2;
    /*! Drift velocity for injection- Direction Z */
    double *w0_inj;
    double *w0_inj2;

    /*! Test particles: number of species */
    int TP_ns;
    /*! Test particles: number of particles per cell */
    int *TP_npcel;
    /*! Test particles: number of particles per cell - X direction */
    int *TP_npcelx;
    /*! Test particles: number of particles per cell - Y direction */
    int *TP_npcely;
    /*! Test particles: number of particles per cell - Z direction */
    int *TP_npcelz;
    /*! Test particles: number of particles array for different species */
    long *TP_np;
    /*! Test particles: maximum number of particles array for different species */
    long *TP_npMax;
    /*! Test particles: charge to mass ratio array for different species */
    double *TP_qom;
    /*! Test particles: charge to mass ratio array for different species */
    double *TP_rhoINIT;
    /*! Test particles: thermal velocity - Direction X */
    double *TP_uth;
    /*! Test particles: thermal velocity - Direction Y */
    double *TP_vth;
    /*! Test particles: thermal velocity - Direction Z */
    double *TP_wth;
    /*! Test particles: Drift velocity - Direction X */
    double *TP_u0;
    /*! Test particles: Drift velocity - Direction Y */
    double *TP_v0;
    /*! Test particles: Drift velocity - Direction Z */
    double *TP_w0;
    /*! object center - X direction */
    double *TP_x_center;
    /*! object center - Y direction */
    double *TP_y_center;
    /*! object center - Z direction */
    double *TP_z_center;
    /*! object size - assuming a cubic box */
    double *TP_L_square;

    /*! Case type */
    string Case;
    /*! Scheme type */
    string Scheme;
    /*! Fields initialization type */
    string FieldsInit;
    /*! Particle initialization type */
    string PartInit;
    /*! Particle injection type */
    string PartInj;
    /*! Output writing method */
    string wmethod;
    /*! Simulation name */
    string SimName;
    /*! Poisson correction flag */
    string PoissonCorrection;
    /** Moving Average value for rho density (Poisson correction) */
    double PoissonMArho, PoissonMAdiv, PoissonMAres;;
    /*! Frequency Poisson correction */
    int PoissonFreq;
    /*! Langdon correction flag */
    double LangdonCorrection;
    /*! Charge Conserving  flag */
    bool ChargeConserving;
    /*! Gauss's law particle-position correction: [ no | global ] */
    string GaussCorrection;
    double GaussEpsilon, GaussGamma, GaussMaxShift;
    int GaussDiagnostic;
    /*! Symmetric PArticles  flag */
        bool SymmetricParticles;

    /*! HDF5 initial solution flag */
    bool SolInit;
    /*! Static field flag */
    bool StaticField;

    /*! TrackParticleID */
    bool *TrackParticleID;
    /*! SaveDirName */
    string SaveDirName;
    /*! RestartDirName */
    string RestartDirName;
    /*! get inputfile */
    string getinputfile();
    /*! restart_status 0 --> no restart; 1--> restart, create new; 2--> restart, append; */
    int restart_status;
    /*! last cycle */
    int last_cycle;
    /*! current cycle */
    int current_cycle;

    /*! Boundary condition on particles 0 = exit 1 = perfect mirror 2 = riemission */
    /*! Boundary Condition Particles: FaceXright */
    int bcPfaceXright;
    /*! Boundary Condition Particles: FaceXleft */
    int bcPfaceXleft;
    /*! Boundary Condition Particles: FaceYright */
    int bcPfaceYright;
    /*! Boundary Condition Particles: FaceYleft */
    int bcPfaceYleft;
    /*! Boundary Condition Particles: FaceYright */
    int bcPfaceZright;
    /*! Boundary Condition Particles: FaceYleft */
    int bcPfaceZleft;


    /*! Field Boundary Condition 0 = Dirichlet Boundary Condition: specifies the valueto take pn the boundary of the domain 1 = Neumann Boundary Condition: specifies the value of derivative to take on the boundary of the domain 2 = Periodic Condition */
    /*! Boundary Condition Electrostatic Potential: FaceXright */
    int bcPHIfaceXright;
    /*! Boundary Condition Electrostatic Potential:FaceXleft */
    int bcPHIfaceXleft;
    /*! Boundary Condition Electrostatic Potential:FaceYright */
    int bcPHIfaceYright;
    /*! Boundary Condition Electrostatic Potential:FaceYleft */
    int bcPHIfaceYleft;
    /*! Boundary Condition Electrostatic Potential:FaceZright */
    int bcPHIfaceZright;
    /*! Boundary Condition Electrostatic Potential:FaceZleft */
    int bcPHIfaceZleft;

    /*! Boundary Condition EM Field: FaceXright */
    int bcEMfaceXright;
    /*! Boundary Condition EM Field: FaceXleft */
    int bcEMfaceXleft;
    /*! Boundary Condition EM Field: FaceYright */
    int bcEMfaceYright;
    /*! Boundary Condition EM Field: FaceYleft */
    int bcEMfaceYleft;
    /*! Boundary Condition EM Field: FaceZright */
    int bcEMfaceZright;
    /*! Boundary Condition EM Field: FaceZleft */
    int bcEMfaceZleft;


    /*! current sheet thickness (GEM) or delete particle parameter */
    double delta;
    int    deltaBCtype;
    /* Amplitude of the field */
    double B0x;
    double B0y;
    double B0z;
    double B1x;
    double B1y;
    double B1z;
    double B0x_ext;
    double B0y_ext;
    double B0z_ext;
    double E0x;
    double E0y;
    double E0z;
    double E0x_ext;
    double E0y_ext;
    double E0z_ext;

    double TimeScale;

    /*! boolean value for verbose results */
    bool verbose;
    /*! RESTART */
    bool RESTART1;
    /*! SOLINIT */
    bool SOLINIT1;

    /*! velocity of the injection from the wall */
    double* Vinj;

    /*! CG solver stopping criterium tolerance */
    double CGtol;
    /*! GMRES solver stopping criterium tolerance (Maxwell equations) */
    double GMREStol;
    /*! GMRES solver stopping criterium tolerance (Poisson equation) */
    double POISStol;
    /*! mover predictor correcto iteration */
    int NiterMover;
    /*! Max iterations for GMRES */
    int NiterGMRES;

    /*! Limits the motion of the particles to one cell */
    bool CFL_Particle;
    
    /*! Save Heat Flux Tensor */
    bool SaveHeatFluxTensor;
    /*! Output for field */
    int FieldOutputCycle;
    /*! Burst output: print fields for last N cycles before each FieldOutputCycle (0 = off) */
    int BurstOutput;
    /*! Output for particles */
    int ParticlesOutputCycle;
    /*! Output for downsampled particles */
    int ParticlesDownsampleOutputCycle;
    /*! particle downsampling factor */
    int ParticlesDownsampleFactor;
    /*! Stuff for particle distributions */
    int DistOutputCycle;
    int DistNbins;
    double DistMinVel;
    double DistMaxVel;
    /*! VDF output cycle (0 = off) */
    int VDFOutputCycle;

    /*! Output for test particles */
    int TestParticlesOutputCycle;
    /*! restart cycle */
    int RestartOutputCycle;
    /*! Output for diagnostics */
    int DiagnosticsOutputCycle;
    /*! Output to virtual particles */
    int VirtualProbesOutputCycle;

    /** Cylindrical coordinates */
    int Cylindrical;
    /** Lagrangian frame of reference */
    int Lagrangian;
    /** Number of dimension of the problem */
    int ndim;
    /** Bulk velocity (for the Lagrangian reference frame */
    double u_bulk, v_bulk, w_bulk;

    /** Initial current equal zero */
    int zeroCurrent;

    /** Memory per process for the particles (Gb) . If -1, it is not used */
    double MemPartGb;

    /** Usage of probes */
    string probesFile;
    
    /** Lambda damping */
    string LambdaDamping;

    /** Lambda Removal */
    string LambdaRemoval;

    /** Lambda repopulator */
    string LambdaRepopulator;

    /** Lambda Field */
    string LambdaField;

    /**File with IDs of test particles */
    string testIDfile;

    /** Exact same kinetic energy for all species */
    string sameKineticEnergy;

    /** Maxmium number of particles in the simulation. NPmax = NP0*Fac_maxNP (for injection with rhoINJECT = -1) */
    double Fac_maxNP;
    /** Maxmium number of particles for each injection. NPinj(max) = NP0*Fac_injNP (for injection with rhoINJECT = -1) */
    double Fac_injNP;

    /** Total number of particles per injection (if this value is different from -1, this value is used instead  npcelx_inj, ...) */
    int *NP_inj;
    /** Total charge per injection (if this value is -1, then the initial charge per particle is used) */
    double *QP_inj;

    /** Potential well: width and depth */
    double PW_rmin, PW_rmax, PW_depth;

    /** Potential grids: a cylindrical grid with a fix potential. They creates an external electric
     *  field. When a particle croses the boundary, it has a given probability to be removed */
    int NumPotGrids;
    double *PotGridRadius;
    double *PotGridProbDel;
    double *PotGridPot;

    int itshift;
    int injcycle;
    int CycleStopInject;
    /** Remove the div(E) term from the Maxwell equations */
    string RemoveDivE;
    /** Determines whether to use cur(curl) or -del2 + grad(div) */
    bool CurlCurl;
    /** Exact MAss Matrix Formulation */
    bool ExactMM;
    /** AddExternalCurlB */
    bool AddExternalCurlB;
    /** AddExternalCurlE */
    bool AddExternalCurlE;
    /** EnergyConservingSmoothing */
    bool EnergyConservingSmoothing;
    /** Relativistic formulation ? */
    bool Relativistic;
    /** Relativistic pusher */
    string RelativisticPusher;
    /** Innerobject type, e.g. None or Sphere */
    string InnerObject;
    /* Second injector */
    string secondInjector;
    
    /** Velocity distribution function for each species: 0-> maxwell 1->monoenergetic 2->kappa*/
       int *distr_spec;
    /** Kappa for the kappa distribution*/
       double *k_kappa;

    /** Time Series */
       int ntimes;
       string timeFile;
       double **times;
       double *times_at_time;


};

#endif
