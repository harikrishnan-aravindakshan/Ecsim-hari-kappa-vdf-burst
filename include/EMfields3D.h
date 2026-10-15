/*!************************************************************************* 
 * EMfields3D.h - ElectroMagnetic fields definition 
 * ------------------- 
 *  begin : May 2008 
 *  copyright : KU Leuven 
 *  developers : Stefano Markidis, Giovanni Lapenta, Diego Gonzalez
 *  ************************************************************************* */

#ifndef EMfields3D_H
#define EMfields3D_H

#define ZERO_J0 2.40482555769577
#define ZERO_J1 3.83170597020751

#include <iostream>
#include <sstream>

#include <math.h>
#include <mpi.h>

#include "hdf5.h"

#include "Alloc.h"
#include "Basic.h"
#include "Grid3DCU.h"
#include "TransArraySpace3D.h"
#include "GMRES.h"
#include "Collective.h"
#include "ComNodes3D.h"
#include "ComInterpNodes3D.h"
#include "asserts.h"
#include "BCStructure.h"
#include "NeighboringNodes.h"

#include <complex>

using std::cout;
using std::cerr;
using std::endl;

/*! Electromagnetic fields and sources defined for each local grid, and for an implicit maxwell's solver @date May 2008 @par Copyright: (C) 2008 KUL @author Stefano Markidis, Giovanni Lapenta. @version 3.0 */

class EMfields3D                // :public Field
{
  public:
    /*! constructor */
    EMfields3D(Collective * col, Grid * grid, VirtualTopology3D* vct);
    /*! destructor */
    ~EMfields3D();

    /* Set all the arrays to zero */
    void setAllzero();

    /*! initialize the electromagnetic fields with constant values */
    void init(VirtualTopology3D * vct, Grid * grid, Collective *col);
    /* Double Harris sheet in relativistic equilibrium --- pair plasmas */
    void initDoubleHarrisRel_pairs(VirtualTopology3D * vct, Grid * grid, Collective *col);
    /* Double Harris sheet in relativistic equilibrium --- ion-electron plasmas */
    void initDoubleHarrisRel_ionel(VirtualTopology3D * vct, Grid * grid, Collective *col);
    /* Quasi-1D double periodic shock */
    void initShock1D_DoublePeriodic(VirtualTopology3D * vct, Grid * grid, Collective *col);
    /* Quasi-1D shock driven by double periodic piston */
    void initShock1D_DoublePiston(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initLangevinAntenna(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initForcedDynamo(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initGEM(VirtualTopology3D * vct, Grid * grid, Collective *col);
    /*! initiliaze Harris plus background but with less shear a-la Fujimoto */
    void initHarrisNoVelShear(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initDoubleGEM(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initDoublePeriodicHarrisWithGaussianHumpPerturbation(VirtualTopology3D * vct, Grid * grid, Collective *col);
    /*! as initDoublePeriodicHarrisWithGaussianHumpPerturbation, with a divergence-free perturbation (Case = DoubleHarrisDivFree) */
    void initDoublePeriodicHarrisDivFree(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initDoublePeriodicHarrisWithoutPerturbation(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initDoublePeriodicHarrisKappaWithoutPerturbation(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initDoublePeriodicHarrisKappa(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initKAWTurbulencePert(VirtualTopology3D * vct, Grid * grid, Collective *col, double mime, double TiTe);
    void initKAWTurbulenceMulti(VirtualTopology3D * vct, Grid * grid, Collective *col, double mime, double TiTe, double * brms);
    void initShearFlowFLR(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initShearFlowFLRreflective(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void tangential_discontinuity(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initAnnularHarris(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initWB8(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initPicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initClosedPicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initClosedMirror(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initInfinityMirror(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initMirror(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initWB8_6(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initDiscontinuity(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initDipole(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void setDipoleLagrange(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void setDipoleEuler(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void shiftFields(VirtualTopology3D *vct,int xdir,int ydir,int zdir);
    void initBessel1D(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initBessel2D(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initTEmode(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initTMmode(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initHalfPlanet(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initPulse(VirtualTopology3D * vct, Grid * grid, Collective *col);
    void initFluxRope(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initForceFree(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void initForceFreeOld(VirtualTopology3D *vct, Grid *grid, Collective *col);

    void setRS();

    /* Fix boundary conditions in cylindrical coordinate */
    void fixGhostB();
    /* Apply the same boundary conditions as iPic3D does */
    void fixBgem(Grid * grid, VirtualTopology3D * vct);
    void fixBdiscontinuity(Grid * grid, VirtualTopology3D * vct);

    void fixBC_Image(VirtualTopology3D*, double***, double***, double***, double***, double***, double***);
    void fixBC_B(VirtualTopology3D*, Collective*);
    void fixBC_Source(VirtualTopology3D*, Collective*, double***, double***, double***);
    void fixBC_E(VirtualTopology3D*, Collective*);

    /* Fix planet inner boundary conditions */
    void fixBC_PlanetImage(VirtualTopology3D *vct, Collective *col, Grid *grid,
	 double ***ImX, double ***ImY, double ***ImZ, 
	 double ***nEx, double ***nEy, double ***nEz);
    void fixBC_PlanetSource(VirtualTopology3D *vct, Collective *col, Grid *grid, 
	 double ***SoX, double ***SoY, double ***SoZ);
    void fixBC_Planet_B(VirtualTopology3D *vct, Collective *col, Grid *grid);
  
    void fixBC_Cyl_Source(double ***SoX, double ***SoY, double ***SoZ);
    void fixBC_Cyl_Image(VirtualTopology3D *vct, double ***ImX, double ***ImY, double ***ImZ, double ***nEx, double ***nEy, double ***nEz);
    void fixBC_Cyl_B(VirtualTopology3D *vct);
    
    void BC_E_Poisson(VirtualTopology3D *vct, double ***eX, double ***eY, double ***eZ);

    /*! Calculate Electric field using the implicit Maxwell solver */
    void calculateE(Grid * grid, VirtualTopology3D * vct, Collective *col);
    void calculateB(Grid * grid, VirtualTopology3D * vct, Collective *col);
    /*! Perpare the memory to calculate E */
    void startEcalc(VirtualTopology3D * vct, Collective *col, Grid* grid);
    /*! Frees the memory allocated in startEcalc and apply BC to the field */
    void endEcalc(double* xkrylov, VirtualTopology3D * vct, Collective *col, Grid* grid);
    void electrostaticField(VirtualTopology3D * vct, Collective *col, Grid* grid);
    /*! Perpare the memory to calculate the poisson correction*/
    void startPoissonCorrection(VirtualTopology3D * vct, Collective *col, Grid* grid);
    /*! Applies the Poisson correction */
    void endPoissonCorrection(double* xkrylov, VirtualTopology3D * vct, Collective *col, Grid* grid);
    /*! Image of Maxwell Solver (for SOLVER) */
    void MaxwellImage(double *im, double *vector, Grid * grid, VirtualTopology3D * vct, Collective *col);
    /*! Image of Poisson Solver (for SOLVER) */
    void PoissonImage(double *im, double *vector, Grid * grid, VirtualTopology3D * vct, Collective *col);
    void RhoImage(double *im, double *vector, Grid * grid, VirtualTopology3D * vct, Collective *col);
    /*! Maxwell source term (for SOLVER) */
    void MaxwellSource(double *bkrylov, Grid * grid, VirtualTopology3D * vct, Collective *col);
    /*! Maxwell source term (for SOLVER) */
    void PoissonSource(double *bkrylov, Grid * grid, VirtualTopology3D * vct, Collective *col);
    /* ! Compute electron (species 0) current from Ampere's law */
    void CurrentFromAmpere(VirtualTopology3D * vct, Collective *col, Grid* grid);

    void productMassE(double*, double*, double*, double***, double***, double***, int, int, int);
    double productMassEV(double ***vX, int i, int j, int k, Grid* grid);
    void applySmoothing(double*** d1, double*** d2, double*** d3, int nx, int ny, int nz, VirtualTopology3D * vct, Collective *col);
    void applySmoothing(double*** data, int nx, int ny, int nz, VirtualTopology3D * vct, Collective *col, int dir, double smooth);
    void applySmoothing_dir(double*** data, int nx, int ny, int nz, VirtualTopology3D * vct, Collective *col, int dir, double smooth);
    void centers2nodesB(VirtualTopology3D*, Grid*, Collective*);

    void UpdateRHOcs(Grid * grid);

    /*! communicate ghost for densities and interp rho from node to center */
    void interpDensitiesN2C(VirtualTopology3D * vct, Grid * grid);
    void communicateGhostP2G(VirtualTopology3D * vct);
    void communicateGhostP2G_JP(VirtualTopology3D * vct);
    void communicateGhostP2G_Rho(VirtualTopology3D * vct);
    /*! set to 0 all the densities fields */
    void setZeroDensities();
    void setZeroRho(int i);
    void setZeroMass();
    /*! Sum rhon over species */
    void sumOverSpecies(VirtualTopology3D * vct, Grid * grid);
    void sumOverSpecies_Rho(VirtualTopology3D * vct);
    void interpolateCenterSpecies(Grid* grid, VirtualTopology3D* vct);

    /*! Applies Poisson correction (divergence cleanning) */

    /*! communicate ghost for grid -> Particles interpolation */
    void communicateGhostP2G(int ns, int bcFaceXright, int bcFaceXleft, int bcFaceYright, int bcFaceYleft, VirtualTopology3D * vct);
    /*! add an amount of charge density to charge density field at node X,Y,Z */
    void addRho(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of particles at node X,Y,Z */
    void addN(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of charge at cell X,Y,Z */
    void addQrem(double val, int X, int Y, int Z, int ns);

    void addMass(double val[3][3], int, int, int, int);
    void addMassXX(double val, int, int, int, int);
    void addJxh(double weight[][2][2], int X, int Y, int Z, int is);
    void addJyh(double weight[][2][2], int X, int Y, int Z, int is);
    void addJzh(double weight[][2][2], int X, int Y, int Z, int is);
    void addJx(double weight[][2][2], int X, int Y, int Z, int ns);
    void addJy(double weight[][2][2], int X, int Y, int Z, int ns);
    void addJz(double weight[][2][2], int X, int Y, int Z, int ns);

    /*! add an amount of Energy Flux - direction X  at node X,Y,Z */
    void addEFx(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of Energy Flux - direction Y at node X,Y,Z */
    void addEFy(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of Energy Flux - direction Z at node X,Y,Z */
    void addEFz(double weight[][2][2], int X, int Y, int Z, int is);

    /*! add an amount of Heat flux - direction XXX at node X,Y,Z */
    void addQxxx(double weight[][2][2], int X, int Y, int Z, int is);
    void addQxxy(double weight[][2][2], int X, int Y, int Z, int is);
    void addQxyy(double weight[][2][2], int X, int Y, int Z, int is);
    void addQxzz(double weight[][2][2], int X, int Y, int Z, int is);
    void addQyyy(double weight[][2][2], int X, int Y, int Z, int is);
    void addQyzz(double weight[][2][2], int X, int Y, int Z, int is);
    void addQzzz(double weight[][2][2], int X, int Y, int Z, int is);
    void addQxyz(double weight[][2][2], int X, int Y, int Z, int is);
    void addQxxz(double weight[][2][2], int X, int Y, int Z, int is);
    void addQyyz(double weight[][2][2], int X, int Y, int Z, int is);

    
    /*! add an amount of pressure density - direction XX to current density field at node X,Y,Z */
    void addPxx(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of pressure density - direction XY to current density field at node X,Y,Z */
    void addPxy(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of pressure density - direction XZ to current density field at node X,Y,Z */
    void addPxz(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of pressure density - direction YY to current density field at node X,Y,Z */
    void addPyy(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of pressure density - direction YZ to current density field at node X,Y,Z */
    void addPyz(double weight[][2][2], int X, int Y, int Z, int is);
    /*! add an amount of pressure density - direction ZZ to current density field at node X,Y,Z */
    void addPzz(double weight[][2][2], int X, int Y, int Z, int is);

    /*! Perfect conductor boundary conditions LEFT wall */
    void perfectConductorLeft(double ***imageX, double ***imageY, double ***imageZ, double ***vectorX, double ***vectorY, double ***vectorZ, int dir, Grid * grid);
    /*! Perfect conductor boundary conditions RIGHT wall */
    void perfectConductorRight(double ***imageX, double ***imageY, double ***imageZ, double ***vectorX, double ***vectorY, double ***vectorZ, int dir, Grid * grid);
    /*! Perfect conductor boundary conditions for source LEFT wall */
    void perfectConductorLeftS(double ***vectorX, double ***vectorY, double ***vectorZ, int dir);
    /*! Perfect conductor boundary conditions for source RIGHT wall */
    void perfectConductorRightS(double ***vectorX, double ***vectorY, double ***vectorZ, int dir);

    /*! Calculate the sysceptibility tensor on the boundary */
    void sustensorRightX(double **susxx, double **susyx, double **suszx);
    void sustensorLeftX (double **susxx, double **susyx, double **suszx);
    void sustensorRightY(double **susxy, double **susyy, double **suszy);
    void sustensorLeftY (double **susxy, double **susyy, double **suszy);
    void sustensorRightZ(double **susxz, double **susyz, double **suszz);
    void sustensorLeftZ (double **susxz, double **susyz, double **suszz);

    /*! Set the external electric field */
    void setPotentialWell(Grid* grid, Collective* col);

    /*! Set the external electric field due to a collection of cylindircal girds with a fix charge*/
    void setPotGridFields(Grid* grid, Collective* col);

    /*! Set the external magnetic field created by 6 coils */
    void setBext_6coils(VirtualTopology3D *vct, Grid *grid, Collective *col);
    /*! Set the external magnetic field created by 2 coils */
    void setBext_2coils(VirtualTopology3D *vct, Grid *grid, Collective *col);
    /*! Set the external magnetic field for the picket fence case */
    void setBext_PicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void setBext_ClosedPicketFence(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void setBext_ClosedMirror(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void setBext_Mirror(VirtualTopology3D *vct, Grid *grid, Collective *col);
    void setBext_InfinityMirror(VirtualTopology3D *vct, Grid *grid, Collective *col);

    /*! get Electric Field component X defined on node(indexX,indexY,indexZ) */
    double &getEx(int indexX, int indexY, int indexZ) const;
    /*! get Electric field X component array */
    double ***getEx();
    double ***getExth();
    double ***getExsm(Collective * col, VirtualTopology3D * vct);
    /*! get Electric field X component cell array without the ghost cells */
    double ***getExc();
    /*! get Electric Field component Y defined on node(indexX,indexY,indexZ) */
    double &getEy(int indexX, int indexY, int indexZ) const;
    /*! get Electric field Y component array */
    double ***getEy();
    double ***getEyth();
    double ***getEysm(Collective * col, VirtualTopology3D * vct);
    /*! get Electric field Y component cell array without the ghost cells */
    double ***getEyc();
    /*! get Electric Field component Z defined on node(indexX,indexY,indexZ) */
    double &getEz(int indexX, int indexY, int indexZ) const;
    /*! get Electric field Z component array */
    double ***getEz();
    double ***getEzth();
    double ***getEzsm(Collective * col, VirtualTopology3D * vct);
    /*! get Electric field Z component cell array without the ghost cells */
    double ***getEzc();
    /*! get Magnetic Field component X defined on node(indexX,indexY,indexZ) */
    double &getBx(int indexX, int indexY, int indexZ) const;
    /*! get Magnetic field X component array */
    double ***getBx();
    /*! get Magnetic field X component cell array without the ghost cells */
    double getBxc(int i, int j, int k);
    /*! get Magnetic field X component cell array without the ghost cells */
    double ***getBxc();
    /*! get Magnetic Field component Y defined on node(indexX,indexY,indexZ) */
    double &getBy(int indexX, int indexY, int indexZ) const;
    /*! get Magnetic field Y component array */
    double ***getBy();
    /*! get Magnetic field Y component cell array without the ghost cells */
    double getByc(int i, int j, int k);
    /*! get Magnetic field Y component cell array without the ghost cells */
    double ***getByc();
    /*! get Magnetic Field component Z defined on node(indexX,indexY,indexZ) */
    double &getBz(int indexX, int indexY, int indexZ) const;
    /*! get Magnetic field Z component array */
    double ***getBz();
    /*! get Magnetic field Z component cell array without the ghost cells */
    double getBzc(int i, int j, int k);
    /*! get Magnetic field Z component cell array without the ghost cells */
    double ***getBzc();
    /*! get particle external force X component array */
    double ***getFpextx(Collective * col, VirtualTopology3D * vct);
    /*! get particle external force Y component array */
    double ***getFpexty(Collective * col, VirtualTopology3D * vct);
    /*! get particle external force Z component array */
    double ***getFpextz(Collective * col, VirtualTopology3D * vct);
    /*! get Fourier coefficients */
    std::complex<double> **getaaF();


    /*! get density on cell(indexX,indexY,indexZ) */
    double &getRHOc(int indexX, int indexY, int indexZ) const;
    /*! get density array on center cell */
    double ***getRHOc();
    /*! get density on cell(indexX,indexY,indexZ) */
    double &getRHOc_avg(int indexX, int indexY, int indexZ) const;
    /*! get density array on center cell */
    double ***getRHOc_avg();
    /*! get density on nodes(indexX,indexY,indexZ) */
    double &getRHOn(int indexX, int indexY, int indexZ) const;
    /*! get density array on nodes */
    double ***getRHOn();
    /*! SPECIES: get density on nodes(indexX,indexY,indexZ) */
    double &getRHOns(int indexX, int indexY, int indexZ, int is) const;
    /*! SPECIES: get density on center cell(indexX,indexY,indexZ) */
    double &getRHOcs(int indexX, int indexY, int indexZ, int is) const;
    /*! SPECIES: get density on center cell(indexX,indexY,indexZ) */
    double ****& getRHOcs();
    /*! SPECIES: get density array on nodes */
    double ****getRHOns();
    /*! SPECIES: get density array on nodes */
    double ***& getRHOns(int is);
    /*! SPECIES: get number of particles array on nodes */
    double ***& getNns(int is);
    double **** getNns();
    /*! SPECIES: get density array on cells without the ghost cells */
    double ***getRHOcs(int is);
    double ***& getRHOcs(int is, int dummy);
    double ***getRhotilde(int is);

    /*! get Residual od DivE  on cell centers (indexX,indexY,indexZ) */
    double &getResDiv(int indexX, int indexY, int indexZ, int is) const;
    /*! get Residual od DivE  on cell centers */
    double ***getResDiv(int is);

    /*! Get Reference State by SPECIES: in cell center(indexX,indexY,indexZ) */
    double getRHOcs_rs(int i, int j, int k, int is);
    /*! get Charge density of species is from source state component Z defined at x, y, z */
    double getRHOs_rs(Grid *grid, double x, double y, double z, int is);


    double getJxcs_rs(int i, int j, int k, int is);
    double getJycs_rs(int i, int j, int k, int is);
    double getJzcs_rs(int i, int j, int k, int is);

    double getUxs_rs(int i, int j, int k, int is);
    double getUys_rs(int i, int j, int k, int is);
    double getUzs_rs(int i, int j, int k, int is);
    /*! get Vx Velocity of species is from source state component Z defined at x, y, z */
    double getUxs_rs(Grid *grid, double x, double y, double z, int is);
    /*! get Vy Velocity of species is from source state component Z defined at x, y, z */
    double getUys_rs(Grid *grid, double x, double y, double z, int is);
    /*! get Vz Velocity of species is from source state component Z defined at x, y, z */
    double getUzs_rs(Grid *grid, double x, double y, double z, int is);


    double getTx_rs(int i, int j, int k, int is);
    double getTy_rs(int i, int j, int k, int is);
    double getTz_rs(int i, int j, int k, int is);
    /*! get Thermal Speed along x of species is from source state component Z defined at x, y, z */
        double getVthxs_rs(Grid *grid, double x, double y, double z, int is);
        /*! get Thermal Speed along y of species is from source state component Z defined at x, y, z */
        double getVthys_rs(Grid *grid, double x, double y, double z, int is);
        /*! get Thermal Speed along z of species is from source state component Z defined at x, y, z */
        double getVthzs_rs(Grid *grid, double x, double y, double z, int is);


    double ***getDivE();
    double ***getDivB();
    double  ***getQrem(int is);
    double ****getQrem();
    double ***getTmpX();
    double ***getRhoAverage();
    double ***getDivAverage();
    double ***getRHOc_avg_sp(int is);

    bool getPCnonzero();

    /** get external magnetic Field component X defined on node(indexX,indexY,indexZ) */
    double &getBx_ext(int indexX, int indexY, int indexZ) const;
    /** get external magnetic Field component Y defined on node(indexX,indexY,indexZ) */
    double &getBy_ext(int indexX, int indexY, int indexZ) const;
    /** get external magnetic Field component Z defined on node(indexX,indexY,indexZ) */
    double &getBz_ext(int indexX, int indexY, int indexZ) const;

    /** get external magnetic Field component X */
    double ***getBx_ext();
    /** get external magnetic Field component Y */
    double ***getBy_ext();
    /** get external magnetic Field component Z */
    double ***getBz_ext();
    /** get external magnetic Field component X */
    double ***&getBx_ext_io();
    /** get external magnetic Field component Y */
    double ***&getBy_ext_io();
    /** get external magnetic Field component Z */
    double ***&getBz_ext_io();
    /** get external magnetic Field component X. Centers */
    double ***getBxc_ext();
    /** get external magnetic Field component Y. Centers */
    double ***getByc_ext();
    /** get external magnetic Field component Z. Centers */
    double ***getBzc_ext();
    /** get external electric Field component X */
    double ***getEx_ext();
    /** get external electric Field component Y */
    double ***getEy_ext();
    /** get external electric Field component Z */
    double ***getEz_ext();

    double ***&getBxTot();
    double ***&getByTot();
    double ***&getBzTot();

    void UpdateFext(int cycle, VirtualTopology3D * vct);
    void UpdateFzro(int cycle, VirtualTopology3D * vct);
    double getFext();
    double getFzro();

    bool getParticleExternalForce();

    /*! get pressure tensor XX for species */
    double ****getpXXsn();
    /*! get pressure tensor XY for species */
    double ****getpXYsn();
    /*! get pressure tensor XZ for species */
    double ****getpXZsn();
    /*! get pressure tensor YY for species */
    double ****getpYYsn();
    /*! get pressure tensor YZ for species */
    double ****getpYZsn();
    /*! get pressure tensor ZZ for species */
    double ****getpZZsn();

    /* get the pressure tensor */
    double ***getPxx(int is);
    double ***getPxy(int is);
    double ***getPxz(int is);
    double ***getPyy(int is);
    double ***getPyz(int is);
    double ***getPzz(int is);

    /*! get Jxh(X,Y,Z) */
    double &getJxh(int indexX, int indexY, int indexZ) const;
    /*! get current -Direction X */
    double ***getJxh();
    /*! get Jyh(X,Y,Z) */
    double &getJyh(int indexX, int indexY, int indexZ) const;
    /*! get current -Direction Y */
    double ***getJyh();
    /*! get Jzh(X,Y,Z) */
    double &getJzh(int indexX, int indexY, int indexZ) const;
    /*! get current -Direction Z */
    double ***getJzh();

    /*! get Jxs(X,Y,Z) */
    double &getJxs(int indexX, int indexY, int indexZ, int is) const;
    /*! get current -Direction X */
    double ****getJxs();
    double ***getJxs(int is);
    double ***getJx_ext();
    /*! get Jy(X,Y,Z) */
    double &getJys(int indexX, int indexY, int indexZ, int is) const;
    /*! get current -Direction Y */
    double ****getJys();
    double ***getJys(int is);
    double ***getJy_ext();
    /*! get Jz(X,Y,Z) */
    double &getJzs(int indexX, int indexY, int indexZ, int is) const;
    /*! get current -Direction Z */
    double ****getJzs();
    double ***getJzs(int is);
    double ***getJz_ext();

    /*! SPECIES: get Energy Fluxes  */
    double ***&getEFxs(int is);
    double ***&getEFys(int is);
    double ***&getEFzs(int is);
    double ****getEFxs();
    double ****getEFys();
    double ****getEFzs();

    double ***&getQxxxs(int is);
    double ****getQxxxs();
    double ***&getQxxys(int is);
    double ****getQxxys();
    double ***&getQxyys(int is);
    double ****getQxyys();
    double ***&getQxzzs(int is);
    double ****getQxzzs();
    double ***&getQyyys(int is);
    double ****getQyyys();
    double ***&getQyzzs(int is);
    double ****getQyzzs();
    double ***&getQzzzs(int is);
    double ****getQzzzs();
    double ***&getQxyzs(int is);
    double ****getQxyzs();
    double ***&getQxxzs(int is);
    double ****getQxxzs();
    double ***&getQyyzs(int is);
    double ****getQyyzs();

   
    double getJxcs (int i,int j,int k, int is);
    double getJycs (int i,int j,int k, int is);
    double getJzcs (int i,int j,int k, int is);



    /*! get the electric field energy */
    double getEenergy();
    double getEenergyRemoved(bool save);
    /*! get the magnetic field energy */
    double getBtotenergy();
    double getBextenergy();
    double getBintenergy();


    /*! print electromagnetic fields info */
    void print(void) const;

    // OpenBC
    void updateInfoFields(Grid *grid,VirtualTopology3D *vct,Collective *col);

    void testCurl(Grid* grid, int mode);
    void testDivergence(Grid* grid, int mode);
    void testGradient(Grid* grid, int mode);
    void testDivCurl(Grid* grid, VirtualTopology3D* vct, int mode);
    void testCurlGrad(Grid* grid, VirtualTopology3D* vct, int mode);
    void testLaplacian(Grid* grid, VirtualTopology3D* vct, int mode);
    void computeRhotilde(VirtualTopology3D * vct, Collective *col, Grid* grid, int is);
    void testJdotE(Grid* grid, double deltaK);
    void PoyntingFluxTest();

    void updateLagrangianFrame(VirtualTopology3D * vct, Collective *col);
    void setLagrangianFrame(VirtualTopology3D* vct, Grid* grid, Collective* col, bool mode);
    void setZeroCurrent(VirtualTopology3D * vct);
    void updateEext(VirtualTopology3D* vct, Grid* grid, Collective* col);
    void updateExternalFields(VirtualTopology3D* vct, Grid* grid, Collective* col, int cycle);
    void updateParticleExternalForces(VirtualTopology3D* vct, Grid* grid, Collective* col, int cycle);

    void chargeFromCurrent(Grid* grid, VirtualTopology3D * vct);

    void copyCharge();
    void computeRhoINJ();

    //MHD Buffer Zone
    void setMHDBufferZone(Grid *grid, VirtualTopology3D * vct, Collective* col);

    void RescaleFields(Grid *grid, Collective* col);
    void evolveLambda(VirtualTopology3D *vct, Grid *grid, Collective *col, double piston);
    void SetLambda(Grid *grid, Collective *col);
    void SetLambda_Harris(Grid *grid, Collective *col);
    void SetLambdaC_Harris(Grid *grid, Collective *col);
    void SetLambda_Sphere(Grid *grid, Collective *col);
    void SetLambdaC_Sphere(Grid *grid, Collective *col);
    void SetLambdaCylinderY(Grid *grid, Collective *col);
    void SetLambdaSmooth(VirtualTopology3D *vct, Grid *grid, Collective *col);
    double ***getLambda();
    double ***getLambdaC();
    /*! get Electric Field component Z defined on node(indexX,indexY,indexZ) */
    double &getLambda(int indexX, int indexY, int indexZ) const;
    /*! get Electric Field component Z defined at x, y, z */
    double getLambda(Grid *grid, double x, double y, double z);

    void MUdot_mm(double ***MUdotX, double ***MUdotY, double ***MUdotZ, double ***tempX, double ***tempY, double ***tempZ,double ***vectX, double ***vectY, double ***vectZ, Grid * grid);


    void setRhoInitIons(Grid* grid, Collective* col);
    void setRhoInit(Grid* grid,Collective* col);
    void setRhoInitFromN(Grid* grid,Collective* col);

    // Set a reference state from an existing state -
    void setReferenceState(Grid* grid,Collective* col, VirtualTopology3D * vct);
    // Update a reference state in time - From time analytical formula using inptu file for values
    void updateReferenceState(Grid* grid,Collective* col, VirtualTopology3D * vct, double time);
    // Update a reference state in time - From file read by Collective
    void updateReferenceStateFromFile(Grid* grid,Collective* col, VirtualTopology3D * vct, double time);


    void setFext(int v) { Fext = v; };
    void setFzro(int v) { Fzro = v; };


    void divergenceOfE(Grid* grid, VirtualTopology3D * vct, double ma);
    /*! Gauss's law correction (Chen & Toth 2019, Sec. 2.3.2): solve eq. (36) for phiGauss */
    void gaussGlobalPhi(Grid* grid, VirtualTopology3D * vct, Collective *col, const bool *isElectron);
    /*! Gauss's law residual div(E^{n+1}) - 4 pi rho~_c^{n+1} on the centers (into gaussRhs); returns global mean, rms, max */
    void gaussResidual(Grid* grid, Collective *col, double &mean, double &rms, double &maxabs);
    /*! write the Gauss's law residual (diagnostic) */
    void writeGaussResidual(Grid* grid, VirtualTopology3D * vct, Collective *col, int cycle, bool writeMap);
    /*! potential of the Gauss's law correction, defined on centers */
    double ***getPhiGauss();
    /*! electron charge density used by the Gauss's law correction, defined on nodes */
    double ***getRhoeGauss();
    void divergenceOfB(Grid* grid, VirtualTopology3D * vct);
    void timeAveragedRho(Grid* grid, VirtualTopology3D * vct, double ma);
    void timeAveragedDivE(Grid* grid, VirtualTopology3D * vct, double ma);

    /* ********************************* // VARIABLES ********************************* */
  private:
    /*! light speed */
    double c;
    /* 4*PI for normalization */
    double FourPI;
    /*! time step */
    double dt;
    /*! decentering parameter */
    double th;
    /*! Smoothing value */
    double Smooth;
    int Nvolte;
    /*! delt = c*th*dt */
    double delt;
    /*! number of particles species */
    int ns;
    /*! GEM challenge parameters */
    double B0x, B0y, B0z, delta;
    double E0x, E0y, E0z;
    /*! External uniform electric field */
    double E0x_ext, E0y_ext, E0z_ext;
    /*! External uniform magnetic field */
    double B0x_ext, B0y_ext, B0z_ext;
    double TimeScale;
    /** Earth Model parameters */
    double B1x, B1y, B1z;
    /*! charge to mass ratio array for different species */
    double *qom;
    /*! Boundary electron speed */
    double ue0, ve0, we0;

        /* Poorman mass matrix */
    double *mass_matrix;


    // KEEP IN MEMORY GUARD CELLS ARE INCLUDED
    /*! number of cells - X direction, including + 2 (guard cells) */
    int nxc;
    /*! number of nodes - X direction, including + 2 extra nodes for guard cells */
    int nxn;
    /*! number of cell - Y direction, including + 2 (guard cells) */
    int nyc;
    /*! number of nodes - Y direction, including + 2 extra nodes for guard cells */
    int nyn;
    /*! number of cell - Z direction, including + 2 (guard cells) */
    int nzc;
    /*! number of nodes - Z direction, including + 2 extra nodes for guard cells */
    int nzn;
    /*! local grid boundaries coordinate */
    double xStart, xEnd, yStart, yEnd, zStart, zEnd;
    /*! grid spacing */
    double dx, dy, dz;
    double ***invVOLn, ***invVOLc;
    /*! simulation box length - X direction */
    double Lx;
    /*! simulation box length - Y direction */
    double Ly;
    /*! simulation box length - Z direction */
    double Lz;
    /** source center - X direction   */
    double x_center;
    /** source center - Y direction   */
    double y_center;
    /** source center - Z direction   */
    double z_center;
    /** Characteristic length */
    double L_square;
    /** Coil Parameter: magnetic coil diameter    */
    double coilD;
    /** Coil Parameter: magnetic coil spacing   */
    double coilSpacing;

    /** Number of custom parameters */
    int nparam;
    /** Custom parameters */
    double *input_param;

    /*! Ex: electric field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Ex, ***Ex_poisson;
    /*! Exth: implicit electric field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Exth;
    /*! Ey: electric field Y-component (indexX, indexY, indexZ), defined on nodes */
    double ***Ey, ***Ey_poisson;
    /*! Eyth: implicit electric field Y-component (indexX, indexY, indexZ), defined on nodes */
    double ***Eyth;
    /*! Ez: electric field Z-component (indexX, indexY, indexZ, #species), defined on nodes */
    double ***Ez, ***Ez_poisson;
    /*! Ezth: implicit electric field Z-component (indexX, indexY, indexZ), defined on nodes */
    double ***Ezth;
    /*! Bxc: magnetic field X-component (indexX, indexY, indexZ), defined on central points between nodes */
    double ***Bxc;
    /*! Byc: magnetic field Y-component (indexX, indexY, indexZ), defined on central points between nodes */
    double ***Byc;
    /*! Bzc: magnetic field Z-component (indexX, indexY, indexZ), defined on central points between nodes */
    double ***Bzc;
    /*! Bxn: magnetic field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Bxn;
    /*! Byn: magnetic field Y-component (indexX, indexY, indexZ), defined on nodes */
    double ***Byn;
    /*! Bzn: magnetic field Z-component (indexX, indexY, indexZ), defined on nodes */
    double ***Bzn;

    /*! Particle external force components */
    double ***Fpextx;
    double ***Fpexty;
    double ***Fpextz;

    /*! Helper arrays for special cases */
    std::complex<double>** aaFourier;
    std::complex<double>** daaF;
    std::complex<double> an[32];

    // *************************************
    // ARRAYs for Reference state (e.g. for MHD) -
    //  All are assumed to be node centered
    // ************************************
    /*! Ex_rs: electric field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Ex_rs;
    /*! Ey_rs: electric field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Ey_rs;
    /*! Ez_rs: electric field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Ez_rs;
    /*! Bx_rs: magnetic field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Bx_rs;
    /*! By_rs: magnetic field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***By_rs;
    /*! Bz_rs: magnetic field X-component (indexX, indexY, indexZ), defined on nodes */
    double ***Bz_rs;

    /*! Bxc_rs: magnetic field X-component (indexX, indexY, indexZ), defined on centeres */
    double ***Bxc_rs;
    /*! Byc_rs: magnetic field X-component (indexX, indexY, indexZ), defined on centeres */
    double ***Byc_rs;
    /*! Bzc_rs: magnetic field X-component (indexX, indexY, indexZ), defined on centeres */
    double ***Bzc_rs;

    /*! SPECIES: charge density for each species, defined on nodes */
    double ****rhons_rs;
    /*! SPECIES: current density X-component, defined on nodes */
    double ****Jxs_rs;
    /*! SPECIES: current density Y-component, defined on nodes */
    double ****Jys_rs;
    /*! SPECIES: current density Z-component, defined on nodes */
    double ****Jzs_rs;
    /*! SPECIES: pressure tensor component-XX, defined on nodes */
    double ****pXXsn_rs;
    /*! SPECIES: pressure tensor component-XY, defined on nodes */
    double ****pYYsn_rs;
    /*! SPECIES: pressure tensor component-XZ, defined on nodes */
    double ****pZZsn_rs;
    /*! SPECIES: charge density for each species, defined on centers */
    double ****rhocs_rs;
    // *************************************
    // TEMPORARY ARRAY
    // ************************************
    /*!some temporary arrays (for calculate hat functions) */
    double ***tempXC;
    double ***tempYC;
    double ***tempZC;
    double ***tempXC2;
    double ***tempYC2;
    double ***tempZC2;
    double ***tempXN;
    double ***tempYN;
    double ***tempZN;
    /*! other temporary arrays (in MaxwellSource) */
    double ***tempC;
    double ***tempX;
    double ***tempY;
    double ***tempZ;
    double ***temp2X;
    double ***temp2Y;
    double ***temp2Z;
    double ***temp3X;
    double ***temp3Y;
    double ***temp3Z;
    /*! and some for MaxwellImage */
    double ***imageX;
    double ***imageY;
    double ***imageZ;
    double ***vectX;
    double ***vectY;
    double ***vectZ;
    double ***arr;


    // *******************************************************************************
    // *********** SOURCES **
    // *******************************************************************************

    /*! Ion charge from previous time step (for computing charge from current) */
    double ***rhon_ion;
    /*! Charge density, defined on central points of the cell */
    double ***rhoc;
    /*! Time averaged charge density, defined on nodes */
    double ***rhoc_avg;
    /*! Time averaged charge density, defined on nodes */
    double ****rhoc_avg_sp;
    /*! Time averaged charge density, defined on nodes */
    //double ***rhoc_avg_ele;
    /*! Time averaged ion charge density, defined on nodes */
    //double ***rhoc_avg_ion;
    /*! Residual divergence equation, defined on centers */
    double ****resdiv;
    /*! Time averaged charge density, defined on nodes */
    double ***rhon_average;
    /*! Time averaged divergence of E, defined on centers */
    double ***divE_average;
    /*! Charge density, defined on nodes */
    double ***rhon;
    /*! Charge density, defined on nodes, before removing and adding particles (for PoissonCorrection_B) */
    double ***rhon_old;
    /*! Charge density injected, defined on nodes injected */
    double ***rhon_inj;
    /*! SPECIES: charge density for each species, defined on nodes */
    double ****rhons;
    /*! SPECIES: charge density for each species, defined on central points of the cell */
    double ****rhocs;
    /*! SPECIES initial: charge density for each species, defined on central points of the cell */
    //double ****rhocs0;
    /* Rhotilde: density to compute the charge of each particles to achieve rho when interpolate from particles to nodes */
    double ****rhotilde;
    /*! Implicit current density X-component, defined on nodes */
    double ***Jxh;
    /*! Implicit current density Y-component, defined on nodes */
    double ***Jyh;
    /*! Implicit current density Z-component, defined on nodes */
    double ***Jzh;
    /*! SPECIES: Implicit current density X-component, defined on nodes */
    double ****Jxhs;
    /*! SPECIES: Implicit current density Y-component, defined on nodes */
    double ****Jyhs;
    /*! SPECIES: Implicit current density Z-component, defined on nodes */
    double ****Jzhs;
   
    /*! SPECIES: current density X-component, defined on nodes */
    double ****Jxs;
    /*! SPECIES: current density Y-component, defined on nodes */
    double ****Jys;
    /*! SPECIES: current density Z-component, defined on nodes */
    double ****Jzs;
    /*! SPECIES: number of particles, defined on nodes */
    double ****Nns;
    /*! SPECIES: Energy Flux density component-X for species, defined on nodes */
    double ****EFxs;
    /*! SPECIES: Energy Flux density component-Y for species, defined on nodes */
    double ****EFys;
    /*! SPECIES: Energy Flux component-Z for species, defined on nodes */
    double ****EFzs;
        /*! SPECIES: Heat Flux density component-XXX for species, defined on nodes */
    double ****Qxxxs;
    /*! SPECIES: Heat Flux density component-XXY for species, defined on nodes */
    double ****Qxxys;
    /*! SPECIES: Heat Flux density component-XYY for species, defined on nodes */
    double ****Qxyys;
    /*! SPECIES: Heat Flux density component-XZZ for species, defined on nodes */
    double ****Qxzzs;
    /*! SPECIES: Heat Flux density component-YYY for species, defined on nodes */
    double ****Qyyys;
    /*! SPECIES: Heat Flux density component-YZZ for species, defined on nodes */
    double ****Qyzzs;
    /*! SPECIES: Heat Flux density component-ZZZ for species, defined on nodes */
    double ****Qzzzs;
    /*! SPECIES: Heat Flux density component-XYZ for species, defined on nodes */
    double ****Qxyzs;
    /*! SPECIES: Heat Flux density component-XXZ for species, defined on nodes */
    double ****Qxxzs;
    /*! SPECIES: Heat Flux density component-YYZ for species, defined on nodes */
    double ****Qyyzs;


    /** Divergence of E */
    double ***divE;
    /** Divergence of B */
    double ***divB;

    /** Electrostatic potential, defined on centers */
    double ***Phic;

    /** Gauss's law correction: potential and source (centers), electron charge density (nodes) */
    double ***phiGauss;
    double ***gaussRhs;
    double ***rhoeGauss;

    /** Charge removed in each cell */
    double ****Qrem;
   
    /*! External magnetic field component-X, defined on nodes */
    double***  Bx_ext;
    /*! External magnetic field component-Y, defined on nodes */
    double***  By_ext;
    /*! External magnetic field component-Z, defined on nodes */
    double***  Bz_ext;
    /*! External magnetic field component-X, defined on centers */
    double***  Bxc_ext;
    /*! External magnetic field component-Y, defined on centers */
    double***  Byc_ext;
    /*! External magnetic field component-Z, defined on centers */
    double***  Bzc_ext;
    /*! External electric field component-X, defined on nodes */
    double***  Ex_ext;
    /*! External electric field component-Y, defined on nodes */
    double***  Ey_ext;
    /*! External electric field component-Z, defined on nodes */
    double***  Ez_ext;

    /*! Initial zero current */
    int zeroCurrent;
    /*! External current: used to asure that Jt = 0 in the initialization */
    double ***Jx_ext;
    double ***Jy_ext;
    double ***Jz_ext;

    /*! Mass matrix */
    double ****Mxx;
    double ****Mxy;
    double ****Mxz;
    double ****Myx;
    double ****Myy;
    double ****Myz;
    double ****Mzx;
    double ****Mzy;
    double ****Mzz;

    NeighboringNodes NeNo; 


    /*! Field Boundary Condition 0 = Dirichlet Boundary Condition: specifies the value to take on the boundary of the domain 1 = Neumann Boundary Condition: specifies the value of derivative to take on the boundary of the domain 2 = Periodic condition */

    /*! Boundary condition for electric field 0 = perfect conductor 1 = magnetic mirror */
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


    /*! GEM Challenge background ion */
    double *rhoINIT;
    double *rhoINJECT;
    /*! Drift of the species */
    bool *DriftSpecies;
    /*! Thermal speeds */
    double  *uth, *vth, *wth;
    /*! Average speeds */
    double  *u0, *v0, *w0;
    /*! Different speeds */
    double  *u1, *v1, *w1;
    /*! Second Thermal speeds */
    double  *uth1, *vth1, *wth1;

    /*! RESTART BOOLEAN */
    int restart1;
    /*! String with the directory for the restart file */
    string RestartDirName;
    /*! Case */
    string Case;
   
    double Fext;
    double Fzro;
    bool Fpext;

    /*! SPECIES: pressure tensor component-XX, defined on nodes */
    double ****pXXsn;
    /*! SPECIES: pressure tensor component-XY, defined on nodes */
    double ****pXYsn;
    /*! SPECIES: pressure tensor component-XZ, defined on nodes */
    double ****pXZsn;
    /*! SPECIES: pressure tensor component-XZ, defined on nodes */
    double ****pYYsn;
    /*! SPECIES: pressure tensor component-YZ, defined on nodes */
    double ****pYZsn;
    /*! SPECIES: pressure tensor component-ZZ, defined on nodes */
    double ****pZZsn;

    /*! GMRES tolerance criterium for stopping iterations */
    double GMREStol;

    /*! Whether to save heat flux tensor*/
    bool SaveHeatFluxTensor;

    /** Cylindrical coordinates */
    int Cylindrical;
    /** Bulk velocity (for the Lagrangian reference frame */
    double u_bulk, v_bulk, w_bulk;

    double ***Lambda;
    double ***LambdaC;
    double ***Mask;
    double ***MaskC;
    int damping;

    double Eenergy;
    double Benergy;
    double EenergyRemoved;
    string case_run;

    bool PCnonzero;
	string scheme;

    /* Internal parameters */
	// Treshold for Lambda damping
	double Lambda_treshold;

	double *times_at_time;

};

typedef EMfields3D Field;
extern double besselJ(int alpha, double x);

#endif
