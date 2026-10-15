/*******************************************************************************************
  Particles3D.h  -  Class for particles of the same species, in a 2D space and 3 component velocity
  -------------------
developers: Stefano Markidis, Enrico Camporeale, Giovanni Lapenta, David Burgess, Diego Gonzalez
 ********************************************************************************************/

#ifndef Part2D_H
#define Part2D_H

#include "Particles3Dcomm.h"

/**
 * 
 * Class for particles of the same species, in a 2D space and 3 component velocity
 * 
 * @date Fri Jun 4 2007
 * @author Stefano Markidis, Giovanni Lapenta
 * @version 2.0
 *
 */
class Particles3D:public Particles3Dcomm {
  public:
    /** constructor */
    Particles3D();
    /** destructor */
    ~Particles3D();
    /** Initial condition: uniform in space and motionless */
    void uniform_background(Grid * grid, Field * EMf);
    /** Initialize particles with a constant velocity in dim direction. Depending on the value of dim:
      <ul>
      <li> dim = 0 --> constant velocity on X direction </li>
      <li> dim = 1 --> constant velocity on Y direction </li>
      </ul>
      */


    void constantVelocity(double vel, int dim, Grid * grid, Field * EMf);
    /** Initial condition: uniform in space and maxwellian in velocity */
    void maxwellian(Grid * grid, Field * EMf, VirtualTopology3D * vct);
    /** Initial condition: uniform in space and maxwellian in velocity */
    void maxwellian_jump(Grid * grid, Field * EMf, VirtualTopology3D * vct);
    /** Initial condition: uniform in space and maxwell-juttner in velocity */
    void MaxwellJuttner(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col);
    /** Double Harris pair-plasma setup */
    void DoubleHarrisRel_pairs(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col);
    /** Double Harris ion-electron setup */
    void DoubleHarrisRel_ionel(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col);
    /** Quasi-1D double periodic shock */
    void Shock1D_DoublePeriodic(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col);
    /** Quasi-1D shock driven by double periodic piston */
    void Shock1D_DoublePiston(Grid * grid, Field * EMf, VirtualTopology3D * vct, Collective * col);
    /** KAW turbulence setup */
    void KAWTurbulencePert(Grid * grid, Field * EMf, VirtualTopology3D * vct, double B0x, double mime, double TiTe, bool symmetric);  
    /** KAW turbulenceMulti setup */
    void KAWTurbulenceMulti(Grid * grid, Field * EMf, VirtualTopology3D * vct, double B0x, double mime, double TiTe, bool symmetric, double brms);  
    void initmaxwellianKHFLR(Collective * col, Grid* grid, Field* EMf, VirtualTopology3D* vct);
    void initmaxwellianKHFLRreflective(Collective * col, Grid* grid, Field* EMf, VirtualTopology3D* vct);
    /** Maxellian random velocity and uniform spatial distribution, goes with Double GEM */
    void MaxwellianDoubleGEM(Grid * grid, Field * EMf, VirtualTopology3D * vct);
    /** Optimized version of MaxwellianDoubleGEM that only creates particles near current sheets */
    void MaxwellianDoubleGEM_QOMCutoff(Grid * grid, Field * EMf, VirtualTopology3D * vct);
    void KappaDoubleGEM(Grid3DCU * grid, EMfields3D * EMf, VirtualTopology3D * vct);
    /** Optimized version of KappaDoubleGEM that only creates particles near current sheets */
    void KappaDoubleGEM_QOMCutoff(Grid3DCU * grid, EMfields3D * EMf, VirtualTopology3D * vct);
    /** Maxellian random velocity and uniform spatial distribution, goes with Tangential Discontinuity*/
    void MaxwellianTangentialDiscontinuity(Grid * grid, Field * EMf, VirtualTopology3D * vct);
    /** Initial condition: localised in a box and monoenergetic in velocity */
    int monoenergetic_box(Grid* grid,Field* EMf, VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple=1.0);
    int maxwell_box(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple);
    int maxwell_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple);
    int maxwell_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple);
    int monoenergetic_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple);
    int monoenergetic_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center, double multiple);
    /** Initial condition: maxwellian with drift for force free */
    void force_free(Grid * grid, Field * EMf, VirtualTopology3D * vct);
    /** Initial condition: uniform in space with Kappa */
    void kappa(Grid * grid, Field * EMf, VirtualTopology3D * vct);
     /* updated definition of kappa distribution in Abdul and Mace vth = sqrt(2T/m) but we use vth = sqrt(T/m) as per our Maxwellian definition*/
     void kappasquare2(Grid * grid, Field * EMf, VirtualTopology3D * vct);
     /** Initial condition: empty system */
    void empty(Grid* grid,Field* EMf, VirtualTopology3D* vct);
       
    /* Initial contidion: drift velocity from fields + maxwellian distribution.*/
    void MaxwellianFromFieldFile(Grid* grid,Field* EMf,VirtualTopology3D* vct);
    /* Initial contidion: drift velocity from fields + maxwellian distribution. Call symmetric phase space generator*/
    void MaxwellianFromFieldFileSymmetry(Grid* grid,Field* EMf,VirtualTopology3D* vct);


    /** Linear_perturbation */
    void linear_perturbation(double deltaBX, double kx, double ky, double theta, double omega_r, double omega_i, double Ex_mod, double Ex_phase, double Ey_mod, double Ey_phase, double Ez_mod, double Ez_phase, double Bx_mod, double Bx_phase, double By_mod, double By_phase, double Bz_mod, double Bz_phase, Grid * grid, Field * EMf, VirtualTopology3D * vct);
    /**Add a periodic perturbation in velocity exp i(kx - \omega t); deltaBoB is the ratio (Delta B / B0) **/
    void AddPerturbationJ(double deltaBoB, double kx, double ky, double Bx_mod, double By_mod, double Bz_mod, double jx_mod, double jx_phase, double jy_mod, double jy_phase, double jz_mod, double jz_phase, double B0, Grid * grid);
    /** Linear delta f for bi-maxwellian plasma */
    double delta_f(double u, double v, double w, double x, double y, double kx, double ky, double omega_re, double omega_i, double Ex_ampl, double Ex_phase, double Ey_ampl, double Ey_phase, double Ez_ampl, double Ez_phase, double theta, Field * EMf);
         /** particle injector */
    double interval_overlap(double xd0, double xd1, double xp0, double xp1, double& xstart_interval);
    int injector_rand_box(Grid* grid,VirtualTopology3D* vct, Field* EMf, Collective* col, double x_center_inject, double y_center_inject, double z_center_inject, double L_inject);
    /** particle injector monoenergetic*/
    int injector_rand_box_mono(Grid* grid,VirtualTopology3D* vct, Field* EMf, Collective* col, double x_center_inject, double y_center_inject, double z_center_inject, double L_inject);
    /** Injector designed to work for cartesian and cylindrical base don initial setup */
    int inject_maxwell_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center 
                                                                                   , double u0_inj,  double v0_inj,  double w0_inj
                                                                                   , double uth_inj, double vth_inj, double wth_inj);
    int inject_maxwell_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col);
    /** Injector designed to work for cartesian and cylindrical base don initial setup */
    int inject_mono_sphere(Grid* grid,Field* EMf,VirtualTopology3D* vct, double L_square, double x_center, double y_center, double z_center
                                                                                   , double u0_inj,  double v0_inj,  double w0_inj
                                                                                   , double uth_inj, double vth_inj, double wth_inj);
    int inject_mono_cylinderY(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col);
    int inject_maxwell_balance(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col , double &Qlost, double &Klost, int &Nlost, double &facV);
    int inject_mono_balance(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col, double &Qlost, double &Klost, int &Nlost, double &facV);
    /** Derivative of f0 wrt vpar */
    double df0_dvpar(double vpar, double vperp);
    /** Derivative of f0 wrt vperp */
    double df0_dvperp(double vpar, double vperp);
    /** Equilibrium bi-maxwellian f0 */
    double f0(double vpar, double vperp);
    /** Rotate velocities in plane XY of angle theta */
    void RotatePlaneXY(double theta);

    /** mover for the ECIMM algorithm */
    int updateVelocity(Collective * col, Grid * grid, VirtualTopology3D * vct, Field * EMf);
    int updateVelocity_rel(Collective * col, Grid * grid, VirtualTopology3D * vct, Field * EMf);
    int updatePosition(Grid * grid, VirtualTopology3D * vct, Field * EMf);
    /*! Gauss's law correction (Chen & Toth 2019, Sec. 2.3.2): displace the particles by eq. (45) */
    int correctPositionGauss(Grid * grid, VirtualTopology3D * vct, Field * EMf, Collective * col, long long &nclip);
    int mover_PC_sub(Grid * grid, VirtualTopology3D * vct, Field * EMf) ;

    void applyDragInsideSphere(Grid * grid, VirtualTopology3D * vct, double R, double x_center, double y_center, double z_center);

    void get_Bl(const double weights[2][2][2], int ix, int iy, int iz, double& Bxl, double& Byl, double& Bzl, double*** Bx, double*** By, double*** Bz, double*** Bx_ext, double*** By_ext, double*** Bz_ext, double Fext);
    void get_El(const double weights[2][2][2], int ix, int iy, int iz, double& Exl, double& Eyl, double& Ezl, double*** Ex, double*** Ey, double*** Ez);
    void get_weights(Grid * grid, double xp, double yp, double zp, int& ix, int& iy, int& iz, double weights[2][2][2]);
    /** particle repopulator */
    int particle_repopulator(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is);
    /** particle repopulator from reference state*/
    int particle_repopulator_rs(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is);
    /** particle repopulator from reference state*/
    int particle_repopulator_Lambda(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is);

    int shiftParticles(Grid* grid,VirtualTopology3D* vct, Field* EMf, int is, int xdir, int ydir, int zdir);
    /**Assign one specific articles in a uniform array within a cell using Fluid data **/
    void AssignParticleFluid(long long& seed, long long& counter, int i, int j, int k, Grid* grid, Field* EMf);
    /**Assign one specific articles in a uniform array within a cell using Fluid data Symmetry in phase space (twice as many particles)**/
    void AssignParticleFluidSymmetry(long long& seed, long long& counter, int i, int j, int k, Grid* grid, Field* EMf);

    /*! Delete the particles inside the sphere with radius R and center x_center y_center and return the total charge removed */
    double deleteParticlesInsideSphere(Field* EMf, double R, double x_center, double y_center, double z_center);
    void bounceParticlesOnSphere(Field* EMf, double R, double x_center, double y_center, double z_center);
    /** Delete the particles outside the sphere with radius R and center x_center y_center */
    double deleteParticlesOutsideSphere(Field* EMf, double R, double x_center, double y_center, double z_center);
    /** Delete the particles outside the cube with dimension L */
    double deleteParticlesOutsideBox(Field* EMf, double L);
    double deleteParticlesInsideBox(Field* EMf, double xbeg, double xend, double ybeg, double yend, double zbeg, double zend);
    double deleteParticlesOuterFrame(Field* EMf, double multx, double multy, double multz);
    double deleteParticlesOuterCylinderY(Field* EMf, double R, double center_x, double center_z);
    double reflectParticlesOuterCylinderY(Field* EMf, double R, double center_x, double center_z);
    double deleteParticlesInsideTorus_XZ(Field* EMf, double R_torus, double r_torus, double x_center, double y_center, double z_center);
    /*! Delete the particles where Lambda>0.1 (interpolarted to the particle location) */
    double deleteParticlesLambda(Grid * grid, VirtualTopology3D * vct, Field* EMf);
    /*! Delete the particles in cells where Lambda>0.1 */
    double deleteParticlesLambdaCell(Grid * grid, VirtualTopology3D * vct, Field* EMf);

    /*! Bounce the particles where Lambda>0.1 */
    void bounceParticlesLambda(Grid * grid, VirtualTopology3D * vct, Field* EMf, double xc, double yc, double zc);
    /*! Bounce the particles right of a piston */
    void bounceParticlesPiston(Grid * grid, VirtualTopology3D * vct, Field* EMf, double xc, double yc, double zc, double piston_velocity);

    double ReturnToCenterCircle(double L_outer);
    void fixZcylindrical();
    void fixPosition();
    void fixCharge(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective *col);
    int  updateLagrangianFrame(VirtualTopology3D * vct);
    void setLagrangianFrame(bool mode); 
    void tagParticles();
    int initFromIDfile(int _ns, FilePartID* fileID, Particles3D* part, Collective * col, VirtualTopology3D * vct, Grid * grid);
    void fixKineticEnergy(double Kref, double K, long long np0, long long np1, double fac);
    double deleteParticlesCrossCylinderProb(Grid* grid,Field* EMf,VirtualTopology3D* vct, Collective* col);
    /* Generator of the particle velocity according to different distributions */
    void GenerateUVW(long long& counter, double M_u0, double M_v0, double M_w0, double M_uth, double M_vth, double M_wth, Grid* grid);

};


#endif
