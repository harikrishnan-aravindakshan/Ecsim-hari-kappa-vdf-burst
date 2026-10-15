
#include "ECsim.h"
#include "MyClock.h"
#include "Memory.h"
#include "Probes.h"
#include "FilePartID.h"

//#define __ELECTROSTATIC__
using namespace ECsim;

extern MyClock *clocks;

int c_Solver::Init(int argc, char **argv) {

  // initialize MPI environment
  // nprocs = number of processors
  // myrank = rank of tha process*/
  mpi = new MPIdata(&argc, &argv);
  nprocs = mpi->nprocs;
  myrank = mpi->rank;

  clocks = new MyClock(16);
  clocks->start(0);
  clocks->start(15);

  col = new Collective(argc, argv); // Every proc loads the parameters of simulation from class Collective
  verbose = col->getVerbose();
  restart_cycle = col->getRestartOutputCycle();
  virtual_cycle = col ->getVirtualProbesOutputCycle();
  SaveDirName = col->getSaveDirName();
  RestartDirName = col->getRestartDirName();
  restart = col->getRestart_status();
  ns = col->getNs();            // get the number of particle species involved in simulation
  TPns = col->getTP_Ns();          // get the number of test particle species involved in simulation
  first_cycle = col->getLast_cycle() + 1; // get the last cycle from the restart

  piston = col->getLx();
  piston_velocity = col->getVinj(0);

  qom  = new double[ns];
  freqInj  = new int[ns];
  for (int i=0; i < ns; i++) {
    qom[i] = col->getQOM(i);
    freqInj[i] = (int) col->getVinj(i);
  }

  x_center = col->getx_center();
  y_center = col->gety_center();
  z_center = col->getz_center();
  L_square = col->getL_square();

  col->set_injcycle(1);

  if (col->getLagrangian() == 1) {
    double dt0    = col->getDt();
    double dx     = col->getDx();
    double u_bulk = abs(col->getUbulk());
    double t_bulk = dx/u_bulk;

    int itshift = round(t_bulk/dt0);
    dt0 = t_bulk/double(itshift);

    if (myrank == 0) {
      std::cout << " WARNING:  Lagrangian mode with itshift = " << itshift << std::endl;
      std::cout << " WARNING:  dt has been changed from: " << std::endl;
      std::cout << "           dt0 = " << col->getDt() << " to: " << std::endl;
      std::cout << "           dt  = " << dt0 << std::endl;
    }

    col->setDt(dt0);
    col->set_itshift(itshift);
    col->set_injcycle(int(col->get_itshift()/4));
  }

  // initialize the virtual cartesian topology 
  vct = new VCtopology3D(col);
  // Check if we can map the processes into a matrix ordering defined in Collective.cpp
  if (nprocs != vct->getNprocs()) {
    if (myrank == 0) {
      cerr << "Error: " << nprocs << " processes cant be mapped into " << vct->getXLEN() << "x" << vct->getYLEN() << "x" << vct->getZLEN() << " matrix: Change XLEN,YLEN, ZLEN in method VCtopology3D.init()" << endl;
      MPI_Abort(MPI_COMM_WORLD, -1);
      return (-1);
    }
  }
  // We create a new communicator with a 3D virtual Cartesian topology
  vct->setup_vctopology(MPI_COMM_WORLD);
  // initialize the central cell index
 
  nx0 = col->getNxc() / vct->getXLEN(); // get the number of cells in x for each processor
  ny0 = col->getNyc() / vct->getYLEN(); // get the number of cells in y for each processor
  nz0 = col->getNzc() / vct->getZLEN(); // get the number of cells in z for each processor
  // Print the initial settings to stdout and a file
  if (myrank == 0) {
    mpi->Print();
    vct->Print();
    col->Print();
    col->save();
  }
  // Create the local grid
  MPI_Barrier(MPI_COMM_WORLD);
  grid = new Grid3DCU(col, vct);  // Create the local grid
  EMf = new EMfields3D(col, grid, vct);  // Create Electromagnetic Fields Object

  probes = new Probes(col, grid);
  
  // Initialize fields 
  double help1; // generic helper quantity
  if (col->getSolInit()) {
    /* -------------------------------------------- */
    /* If using parallel H5hut IO read initial file */
    /* -------------------------------------------- */
    if (myrank==0) 
      cout << "INIT FIELDS FROM FILE" << endl;
    // External fields are not read from the files:
    int err_Lambda;
    if (col->getCase()=="MHDUCLA")
      err_Lambda = ReadFieldsH5hut(ns, true, true, EMf, col, vct, grid);
    else
      err_Lambda = ReadFieldsH5hut(ns, false, true, EMf, col, vct, grid);
    // Set the values of the potential, lambda, ... accordingly to the input file
    if (col->getCase()=="TwoCoils") {
      EMf->setRhoInit(grid, col);
      EMf->SetLambda(grid, col);
      EMf->setFext(1);
      EMf->setPotentialWell(grid, col);
      EMf->setPotGridFields(grid, col);
      EMf->setBext_2coils(vct, grid, col);
      EMf->setRS();
    } else if (col->getCase()=="SixCoils") {
      EMf->setRhoInit(grid, col);
      EMf->SetLambda(grid, col);
      EMf->setFext(1);
      EMf->setPotentialWell(grid, col);
      EMf->setPotGridFields(grid, col);
      EMf->setBext_6coils(vct, grid, col);
      EMf->setRS();
    } else if (col->getCase()=="Mirror" ) {
      EMf->setRhoInit(grid, col);
      EMf->SetLambda(grid, col);
      EMf->setFext(1);
      EMf->setPotentialWell(grid, col);
      EMf->setBext_Mirror(vct, grid, col);
      EMf->setRS();
    } else if (col->getCase()=="MHDUCLA" || col->getCase()=="GEM"|| col->getCase()=="Discontinuity") {
      //EMf->CurrentFromAmpere(vct, col, grid);
    EMf->setReferenceState(grid, col, vct);
        EMf->setRhoInitFromN(grid, col);
      if (err_Lambda!=0) {
        if (myrank==0) {
        cout <<"##########################################"<< endl;
        cout <<"set lambda"<< endl;
        cout <<"##########################################"<< endl;
        }
        EMf->SetLambda_Harris(grid, col);
        EMf->SetLambdaC_Harris(grid, col);
      }
      EMf->setFext(1);
      //EMf->RescaleFields(grid,col);
    } else if (col->getCase()=="PicketFence") {
      EMf->setRhoInit(grid, col);
      EMf->SetLambdaCylinderY(grid, col);
      EMf->setFext(1);
      EMf->setPotentialWell(grid, col);
      EMf->setPotGridFields(grid, col);
      EMf->setBext_PicketFence(vct, grid, col);
      EMf->setRS();
    } else if (col->getCase()=="ClosedPicketFence") {
      EMf->setRhoInit(grid, col);
      EMf->SetLambdaCylinderY(grid, col);
      EMf->setFext(1);
      EMf->setPotentialWell(grid, col);
      EMf->setPotGridFields(grid, col);
      EMf->setBext_ClosedPicketFence(vct, grid, col);
      EMf->setRS();
    } else if (col->getCase()=="ClosedMirror") {
      EMf->setRhoInit(grid, col);
      EMf->SetLambdaCylinderY(grid, col);
      EMf->setFext(1);
      EMf->setPotentialWell(grid, col);
      EMf->setPotGridFields(grid, col);
      EMf->setBext_ClosedMirror(vct, grid, col);
      EMf->setRS();
    } else if (col->getCase()=="InfinityMirror") {
      EMf->setRhoInit(grid, col);
      EMf->SetLambdaCylinderY(grid, col);
      EMf->setFext(1);
      EMf->setPotentialWell(grid, col);
      EMf->setPotGridFields(grid, col);
      EMf->setBext_InfinityMirror(vct, grid, col);
      EMf->setRS();
    }
    if (col->getInnerObject()=="Sphere") {
      EMf->SetLambda_Sphere(grid, col);
      EMf->SetLambdaC_Sphere(grid, col);
    }

  }
  else {
    // Initialize the fields depending on the case. If the case is not on the list
    // the fields are initiallized to zero.
    if (col->getRelativistic()) { // RELATIVISTIC CASES
      if      (col->getCase()=="DoubleHarrisRel_pairs") EMf->initDoubleHarrisRel_pairs(vct,grid,col);
      else if (col->getCase()=="DoubleHarrisRel_ionel") EMf->initDoubleHarrisRel_ionel(vct,grid,col);
      else if (col->getCase()=="Shock1D_DoublePeriodic") EMf->initShock1D_DoublePeriodic(vct,grid,col);
//      else if (col->getCase()=="Shock1D_DoublePiston") EMf->initShock1D_DoublePiston(vct,grid,col);
      else if (col->getCase()=="ForcedDynamo") EMf->initForcedDynamo(vct,grid,col);
      else if (col->getCase()=="LangevinAntenna") EMf->initLangevinAntenna(vct,grid,col);
      else {
        if (myrank==0) {
          cout << " =============================================================== " << endl;
          cout << " WARNING: The case '" << col->getCase() << "' was not recognized. " << endl;
          cout << "      Running simulation with the default initialization.    " << endl;
          cout << " =============================================================== " << endl;
        }
        EMf->init(vct,grid,col);
      }
    }
    else { // NONRELATIVISTIC CASES
      if      (col->getCase()=="GEM")         EMf->initGEM(vct, grid,col);
      else if (col->getCase()=="Discontinuity") EMf->initDiscontinuity(vct, grid,col);
      else if (col->getCase()=="AnnularHarris") EMf->initAnnularHarris(vct, grid,col);
      else if (col->getCase()=="DoubleGEM")   EMf->initDoubleGEM(vct, grid,col);
      else if (col->getCase()=="DoubleHarris") EMf->initDoublePeriodicHarrisWithGaussianHumpPerturbation(vct,grid,col);
      else if (col->getCase()=="DoubleHarrisDivFree") EMf->initDoublePeriodicHarrisDivFree(vct,grid,col);
      else if (col->getCase()=="DoubleHarrisWP") EMf->initDoublePeriodicHarrisWithoutPerturbation(vct,grid,col);
      else if (col->getCase()=="DoubleHarrisKappaWP") EMf->initDoublePeriodicHarrisKappaWithoutPerturbation(vct,grid,col);
      else if (col->getCase()=="DoubleHarrisKappaPertb") EMf->initDoublePeriodicHarrisKappa(vct,grid,col);
      else if (col->getCase()=="KAWTurbulencePert") {
        double mime = fabs(col->getQOM(0)/col->getQOM(1));
        double TiTe = pow(col->getUth(1)/col->getUth(0), 2.0)*mime;
        EMf->initKAWTurbulencePert(vct, grid, col, mime, TiTe);
      }
      else if (col->getCase()=="KAWTurbulenceMulti") {
        double mime = fabs(col->getQOM(0)/col->getQOM(1));
        double TiTe = pow(col->getUth(1)/col->getUth(0), 2.0)*mime;
        EMf->initKAWTurbulenceMulti(vct, grid, col, mime, TiTe, &help1);
      }
      else if (col->getCase()=="KH_FLR")      EMf->initShearFlowFLR(vct, grid, col);
      else if (col->getCase()=="KH_FLR_reflective")      EMf->initShearFlowFLRreflective(vct, grid, col);
      else if (col->getCase()=="Shock1D_DoublePeriodic") EMf->initShock1D_DoublePeriodic(vct,grid,col);
//      else if (col->getCase()=="Shock1D_DoublePiston") EMf->initShock1D_DoublePiston(vct,grid,col);
      else if (col->getCase()=="ForcedDynamo") EMf->initForcedDynamo(vct,grid,col);
      else if (col->getCase()=="LangevinAntenna") EMf->initLangevinAntenna(vct,grid,col);
      else if (col->getCase()=="ForceFree")   EMf->initForceFree(vct, grid,col);
      else if (col->getCase()=="TD")          EMf->tangential_discontinuity(vct,grid,col);
      else if (col->getCase()=="Whistler")    EMf->initDoublePeriodicHarrisWithGaussianHumpPerturbation(vct,grid,col);
      else if (col->getCase()=="TwoCoils")    EMf->initWB8(vct,grid,col);
      else if (col->getCase()=="SixCoils")    EMf->initWB8_6(vct,grid,col);
      else if (col->getCase()=="PicketFence")    EMf->initPicketFence(vct,grid,col);
      else if (col->getCase()=="ClosedPicketFence")    EMf->initClosedPicketFence(vct,grid,col);
      else if (col->getCase()=="ClosedMirror")    EMf->initClosedMirror(vct,grid,col);
      else if (col->getCase()=="InfinityMirror") EMf->initInfinityMirror(vct,grid,col);
      else if (col->getCase()=="Mirror")    EMf->initMirror(vct,grid,col);
      else if (col->getCase()=="Dipole")      EMf->initDipole(vct,grid,col);
      else if (col->getCase()=="Bessel1D")    EMf->initBessel1D(vct,grid,col);
      else if (col->getCase()=="Bessel2D")    EMf->initBessel2D(vct,grid,col);
      else if (col->getCase()=="TEmode")      EMf->initTEmode(vct,grid,col);
      else if (col->getCase()=="TMmode")      EMf->initTMmode(vct,grid,col);
      else if (col->getCase()=="pulse")       EMf->initPulse(vct,grid,col);
      else if (col->getCase()=="HalfPlanet")  EMf->initHalfPlanet(vct,grid,col);
      else if (col->getCase()=="FluxRope")    EMf->initFluxRope(vct,grid,col);
      else if (col->getCase()=="GEMNoVelShear")  EMf->initHarrisNoVelShear(vct, grid,col);
      else if (col->getCase()=="ObjectCharging")   EMf->init(vct,grid,col);
      else if (col->getCase()=="testSheet")   EMf->init(vct,grid,col);
      else {
        if (myrank==0) {
          cout << " =============================================================== " << endl;
          cout << " WARNING: The case '" << col->getCase() << "' was not recognized. " << endl;
          cout << "      Running simulation with the default initialization.    " << endl;
          cout << " =============================================================== " << endl;
        }
        EMf->init(vct,grid,col);
      }
    }
  }

  // PETSc solver:
#ifdef __WITH_PETSC__
  petscSolver_Maxwell = new PetscSolver(EMf, grid, vct, col, PetscSolver::MAXWELL);
  petscSolver_Poisson = new PetscSolver(EMf, grid, vct, col, PetscSolver::POISSON);
#endif

  // Particle initialization:
  part = new Particles3D[ns];

  // If using solinit and PartInit = "File", read the particles from the file
  if (col->getSolInit() && col->getPartInit()=="File") {
    ReadPartclH5hut(ns, part, col, vct, grid);
    for (int i = 0; i < ns; i++) {
      if (col->getTrackParticleID(i)) part[i].tagParticles();
    }
  }
  else if(col->getSolInit() &&  col->getPartInit()=="FileDefault"){
    for (int i = 0; i < ns; i++) {
      part[i].allocate(false, i, 0, col, vct, grid);
      part[i].ReadFromMultipleFiles(false, i, 0, col, vct, grid);
    }
    for (int i = 0; i < ns; i++) {
      if (col->getTrackParticleID(i)) part[i].tagParticles();
    }
  }
  else {
    // If not initialize the particles depending on the case
    for (int i = 0; i < ns; i++) {
      part[i].allocate(false, i, 0, col, vct, grid);
      if (myrank==0) cout << "Particle initial conditions:: " << col->getPartInit() <<endl;
      if (col->getRelativistic()) { // RELATIVISTIC CASES
        if (col->getCase()=="DoubleHarrisRel_pairs") part[i].DoubleHarrisRel_pairs(grid, EMf, vct, col);
        else if (col->getCase()=="DoubleHarrisRel_ionel") part[i].DoubleHarrisRel_ionel(grid, EMf, vct, col);
        else if (col->getCase()=="Shock1D_DoublePeriodic") part[i].Shock1D_DoublePeriodic(grid, EMf, vct, col);
        else if (col->getCase()=="Shock1D_DoublePiston") part[i].Shock1D_DoublePiston(grid, EMf, vct, col);
        else                                      part[i].MaxwellJuttner(grid, EMf, vct, col);
      }
      else { // NONRELATIVISTIC CASES
        // If solinit is used and PartInit = "FromFieldFile", the particles are generated from the values in the field file.
        if      (col->getSolInit() && col->getPartInit() == "FromFieldFile")  {
          part[i].MaxwellianFromFieldFile(grid, EMf, vct);
        }
        else if (col->getSolInit() && col->getPartInit() == "FromFileSymmetry")  {
          part[i].MaxwellianFromFieldFileSymmetry(grid, EMf, vct);
        }
        // If not the particles are initialized depending on the case
        else if (col->getCase()=="DoubleGEM"){
            if (col->getPartInit()=="MaxwellianDoubleGEM_QOMCutoff")
                part[i].MaxwellianDoubleGEM_QOMCutoff(grid, EMf, vct);
            else
                 part[i].MaxwellianDoubleGEM(grid, EMf, vct);
         }
         
         else if (col->getCase()=="DoubleHarrisWP"){ part[i].MaxwellianDoubleGEM(grid, EMf, vct);}
  
      else if (col->getCase()=="DoubleHarrisKappaWP") {
          if (col->getPartInit()=="KappaDoubleGEM_QOMCutoff")
              part[i].KappaDoubleGEM_QOMCutoff(grid, EMf, vct);
          else
              part[i].KappaDoubleGEM(grid, EMf, vct);
     }
     else if (col->getCase()=="DoubleHarrisKappaPertb") {
      if (col->getPartInit()=="KappaDoubleGEM_QOMCutoff")
          part[i].KappaDoubleGEM_QOMCutoff(grid, EMf, vct);
      else
          part[i].KappaDoubleGEM(grid, EMf, vct);
 }
        else if (col->getCase()=="KAWTurbulencePert") {
          double mime = fabs(col->getQOM(0)/col->getQOM(1));
          double TiTe = pow(col->getUth(1)/col->getUth(0), 2.0)*mime;
          part[i].KAWTurbulencePert(grid, EMf, vct, col->getB0x(), mime, TiTe, col->getSymmetricParticles());
        }
        else if (col->getCase()=="KAWTurbulenceMulti") {
          double mime = fabs(col->getQOM(0)/col->getQOM(1));
          double TiTe = pow(col->getUth(1)/col->getUth(0), 2.0)*mime;
          part[i].KAWTurbulenceMulti(grid, EMf, vct, col->getB0x(), mime, TiTe, col->getSymmetricParticles(), help1);
        }
        else if (col->getCase()=="KH_FLR")  part[i].initmaxwellianKHFLR(col, grid, EMf, vct);
        else if (col->getCase()=="KH_FLR_reflective")  part[i].initmaxwellianKHFLRreflective(col, grid, EMf, vct);
        else if (col->getCase()=="Shock1D_DoublePeriodic") part[i].Shock1D_DoublePeriodic(grid, EMf, vct, col);
        else if (col->getCase()=="Shock1D_DoublePiston") part[i].Shock1D_DoublePiston(grid, EMf, vct, col);
        else if (col->getCase()=="ForceFree" || col->getCase()=="DoubleHarris" || col->getCase()=="DoubleHarrisDivFree")      {
          if (col->getSymmetricParticles())
            part[i].MaxwellianFromFieldFileSymmetry(grid, EMf, vct);
          else
            part[i].MaxwellianFromFieldFile(grid, EMf, vct);
        }
        else if (col->getCase()=="AnnularHarris")      part[i].MaxwellianFromFieldFile(grid, EMf, vct);
        else if (col->getCase()=="TD")             part[i].MaxwellianTangentialDiscontinuity(grid, EMf, vct);
        else if (col->getCase()=="Dipole")         part[i].maxwellian(grid, EMf, vct);
        else if (col->getCase()=="FluxRope")       part[i].maxwellian(grid, EMf, vct);
        // For this cases there are two possible velocity distribution: monoenergetic or maxwellian
        else if (col->getCase()=="TwoCoils" || 
           col->getCase()=="SixCoils" ||
           col->getCase()=="Mirror" ) {
          if (col->getRHOinit(i) > 0.0) {
            if (col->getPartInit() == "mono") {
              part[i].monoenergetic_sphere(grid,EMf,vct,L_square,x_center,y_center,z_center, 1.0);  // generated maxwellian in a box
            }
            else {
              part[i].maxwell_sphere(grid,EMf,vct,L_square,x_center,y_center,z_center, 1.0);  // generated maxwellian in a box
            }
          }
          else part[i].empty(grid, EMf, vct);
        }
        else if ( col->getCase()=="PicketFence" || col->getCase()=="InfinityMirror") {
          if (col->getRHOinit(i) > 0.0) {
            if (col->getPartInit() == "mono") {
              part[i].monoenergetic_cylinderY(grid,EMf,vct,L_square,x_center,y_center,z_center, 1.0);  // generated maxwellian in a box
            }
            else {
              part[i].maxwell_cylinderY(grid,EMf,vct,L_square,x_center,y_center,z_center, 1.0);  // generated maxwellian in a box
            }
          }
          else part[i].empty(grid, EMf, vct);
        }
        else if ( col->getCase()=="ClosedPicketFence" || col->getCase()=="ClosedMirror" ) {
          if (col->getRHOinit(i) > 0.0) {
            if (col->getPartInit() == "mono") {
              part[i].monoenergetic_sphere(grid,EMf,vct,L_square,x_center,y_center,z_center, 1.0);  // generated maxwellian in a box
            }
            else {
              part[i].maxwell_sphere(grid,EMf,vct,L_square,x_center,y_center,z_center, 1.0);  // generated maxwellian in a box
            }
          }
          else part[i].empty(grid, EMf, vct);
        }
        else {
          if (col->getPartInit() == "mix") {
            int dis = col->getDistrSpec(i);
            if      (dis == 0) part[i].maxwellian(grid, EMf, vct);
            else if (dis == 1) part[i].monoenergetic_sphere(grid,EMf,vct,2*(col->getLx()+col->getLy()+col->getLz()),col->getLx()/2,col->getLy()/2,col->getLz()/2, 1.0);
            else if (dis == 2) part[i].kappa(grid, EMf, vct);
            else {
              if (myrank == 0) {
                printf("ERROR: unknown velocity distribution (%d)\n", dis);
                MPI_Abort(MPI_COMM_WORLD, -1);
              }
            }
          }
          else if (col->getPartInit() == "mono") {
            part[i].monoenergetic_sphere(grid,EMf,vct,2*(col->getLx()+col->getLy()+col->getLz()),col->getLx()/2,col->getLy()/2,col->getLz()/2, 1.0);  // generated maxwellian in a box
          }
          else if (col->getPartInit() == "kappa") {
            part[i].kappa(grid, EMf, vct);
          }
          else if (col->getPartInit() == "kappasq2") {
            part[i].kappasquare2(grid, EMf, vct);
          }
          else if (col->getPartInit() == "maxwell") {
            part[i].maxwellian(grid, EMf, vct);
          }
          else {
            if (col->getSymmetricParticles())
              part[i].MaxwellianFromFieldFileSymmetry(grid, EMf, vct);
            else
              part[i].MaxwellianFromFieldFile(grid, EMf, vct);
          }
        }
        
        // Compute the charge of the particles using the mass matrices
        //part[i].fixCharge(grid, EMf, vct, col);
    
        // If the run is in cylindrical coordinates, set to zero the z component of the position
        if (col->getCylindrical() == 1) part[i].fixZcylindrical();
    
        if (col->getLagrangian() == 1) part[i].setLagrangianFrame(true);
  
        // If using nzc=1 then z=0 , if using nzc = nyc = 1 then z=y=0
        part[i].fixPosition();
      }
    }
  }

  // Fix the kinetic energy of species (it is done locally) if that option is used
  if ((col->getRHOinit(0) > 0.0)) {
    if (col->getSameKineticEnergy() == "yes") {
      if (myrank == 0) printf("ALL SPECIES WITH THE SAME KINETIC ENERGY: Fixing velocities\n");
      long long np1 = part[0].getNOP();
      double Kref = part[0].getLocalKe(0, np1);
      for (int i=1; i<ns; i++) {
        if (col->getRHOinit(i) > 0.0) {
          long long np1 = part[i].getNOP();
          double K = part[i].getLocalKe(0, np1);
          part[i].fixKineticEnergy(Kref, K, 0, np1, 100);
        }
      }
    }
  }

  // Test particles: do not contribute to the fields equations: same initiallization scheme as the normal particles
  testpart = new Particles3D[TPns];
  if (col->getTestIDfile() == "no") {
    for (int i=0; i<TPns; i++) {
        testpart[i].allocate(true, i, 0, col, vct, grid);
        if (col->getCase()=="DoubleGEM")           testpart[i].MaxwellianDoubleGEM(grid, EMf, vct);
        else if (col->getCase()=="TD")             testpart[i].MaxwellianTangentialDiscontinuity(grid, EMf, vct);
        else if (col->getCase()=="Dipole")         testpart[i].maxwellian(grid, EMf, vct);
        else if (col->getCase()=="FluxRope")       testpart[i].maxwellian(grid, EMf, vct);
        else if (col->getCase()=="TwoCoils" || col->getCase()=="SixCoils" || col->getCase()=="Mirror") {
            if (col->getPartInit() == "mono") {
              testpart[i].monoenergetic_sphere(grid,EMf,vct,col->getTP_L_square(i),col->getTP_x_center(i),col->getTP_y_center(i),col->getTP_z_center(i), 1.0);  // generated maxwellian in a box
            } else {
              testpart[i].maxwell_sphere(grid,EMf,vct, col->getTP_L_square(i),col->getTP_x_center(i),col->getTP_y_center(i),col->getTP_z_center(i) , 1.0);  // generated maxwellian in a box
            }
        } else if (col->getCase()=="PicketFence") {
            if (col->getPartInit() == "mono") {
              testpart[i].monoenergetic_cylinderY(grid,EMf,vct,col->getTP_L_square(i),col->getTP_x_center(i),col->getTP_y_center(i),col->getTP_z_center(i), 1.0);  // generated maxwellian in a box
            } else {
              testpart[i].maxwell_cylinderY(grid,EMf,vct, col->getTP_L_square(i),col->getTP_x_center(i),col->getTP_y_center(i),col->getTP_z_center(i) , 1.0);  // generated maxwellian in a box
            }
        } else if (col->getCase()=="ClosedPicketFence" || col->getCase()=="ClosedMirror") {
            if (col->getPartInit() == "mono") {
              testpart[i].monoenergetic_sphere(grid,EMf,vct,col->getTP_L_square(i),col->getTP_x_center(i),col->getTP_y_center(i),col->getTP_z_center(i), 1.0);  // generated maxwellian in a box
            } else {
              testpart[i].maxwell_sphere(grid,EMf,vct, col->getTP_L_square(i),col->getTP_x_center(i),col->getTP_y_center(i),col->getTP_z_center(i) , 1.0);  // generated maxwellian in a box
            }
        } else testpart[i].maxwellian(grid, EMf, vct);
        
        if (col->getCylindrical() == 1) testpart[i].fixZcylindrical();
    
        if (col->getLagrangian() == 1) testpart[i].setLagrangianFrame(true);
    }
  } else {
    FilePartID* fileID = new FilePartID(col);
    for (int i=0; i<TPns; i++) {
      testpart[i].initFromIDfile(i, fileID, part, col, vct, grid);
    }

    delete fileID;
  }

  if (col->getLagrangian() == 1) EMf->setLagrangianFrame(vct, grid, col, true);
 
  num_proc << myrank;
  if (col->getWriteMethod() == "default" || col->getWriteMethod() == "h5hutmix") {
    // Initialize the output (simulation results and restart file)
    // PSK::OutputManager < PSK::OutputAdaptor > output_mgr; // Create an Output Manager
    // myOutputAgent < PSK::HDF5OutputAdaptor > hdf5_agent; // Create an Output Agent for HDF5 output
    hdf5_agent.set_simulation_pointers(EMf, grid, vct, mpi, col);
    for (int i = 0; i < ns; ++i) {
      hdf5_agent.set_simulation_pointers_part(&part[i]);
    }
    for (int i = 0; i < TPns; ++i) {
      hdf5_agent.set_simulation_pointers_part_TP(&testpart[i]);
    }
    output_mgr.push_back(&hdf5_agent);  // Add the HDF5 output agent to the Output Manager's list
    if (myrank == 0 & restart < 2) {
      hdf5_agent.open(SaveDirName + "/settings.hdf");
      output_mgr.output("collective + total_topology + proc_topology", 0);
      hdf5_agent.close();
      hdf5_agent.open(RestartDirName + "/settings.hdf");
      output_mgr.output("collective + total_topology + proc_topology", 0);
      hdf5_agent.close();
    }
    // Restart
    if (restart == 0) {           // new simulation from input file
      hdf5_agent.open(SaveDirName + "/proc" + num_proc.str() + ".hdf");
      output_mgr.output("proc_topology ", 0);
      hdf5_agent.close();
    }
    else {                        // restart append the results to the previous simulation 
      hdf5_agent.open_append(SaveDirName + "/proc" + num_proc.str() + ".hdf");
      output_mgr.output("proc_topology ", 0);
      hdf5_agent.close();
    }
  }

  Qremoved = new double[ns];
  Kremoved = new double[ns];
  for (int i=0; i<ns; i++) {
    Qremoved[i] = 0.0;
    Kremoved[i] = 0.0;
  }

  Np_init  = new long long[ns];
  Qp_init  = new double[ns];
  Ke_init  = new double[ns];
  for (int i=0; i<ns; i++) {
    Np_init[i] = part[i].getTotalNumPart();
    Qp_init[i] = part[i].getTotalCharge();
    Ke_init[i] = part[i].getKe();
  }

  Eenergy, Benergy, TOTenergy = 0.0, TOTmomentum = 0.0;
  Ke = new double[ns];
  momentum = new double[ns];
  cq = SaveDirName + "/ConservedQuantities.txt";

  //Generates files for Virtual Probes;
  //cout<<"My rank  "<< myrank<< "  "<< num_proc.str() << endl;
  cqsat = SaveDirName + "/VirtualSatelliteTraces" + num_proc.str() + ".txt";
  if (virtual_cycle>0) {
    ofstream my_file(cqsat.c_str(), fstream::binary);
    //cout<<"Initializing sat traces  "<< myrank << endl;

    nsatx=3;
    nsaty=3;
    nsatz=3;
    if (vct->getXLEN() == 1) {
      nsatx=1;
    }
    if (vct->getYLEN() == 1) {
      nsaty=1;
    }
    if (vct->getZLEN() == 1) {
      nsatz=1;
    }
    my_file << nsatx*nsaty*nsatz << "\t" <<nsatx << "\t" <<nsaty << "\t" <<nsatz << endl;
    for (int isat=0; isat < nsatx; isat++) {
        for (int jsat=0; jsat < nsaty; jsat++) {
          for (int ksat=0; ksat < nsatz; ksat++) {
              int index1 = 1+isat*nx0/nsatx+nx0/nsatx/2;
              int index2 = 1+jsat*ny0/nsaty+ny0/nsaty/2;
              int index3 = 1+ksat*nz0/nsatz+nz0/nsatz/2;
            my_file <<  grid->getXC(index1,index2,index3) << "\t" << grid->getYC(index1,index2,index3) << "\t" << grid->getZC(index1,index2,index3) << endl;
        }}}
    my_file.close();
  }

  /* Compute the external current to have the total current equal to zero */
  if (col->getZeroCurrent() == 1) {
    EMf->setZeroDensities();                  // set to zero the densities
    for (int i = 0; i < ns; i++)
      part[i].computeCurrent(EMf, grid, vct);      // interpolate Particles to Grid(Nodes)

    EMf->setZeroCurrent(vct);
  }
  
  #ifdef _CHARGE_FROM_CURRENT_
  if (ns != 2) {
    if (myrank == 0) {
      printf("ERROR: charge from current cannot be used with ns != 2\n\n");
      MPI_Abort(MPI_COMM_WORLD,-1);
    }
  }

  EMf->setZeroRho(0);                  // set to zero the charge density

  for (int i = 0; i < ns; i++) {
    part[i].computeCharge(EMf, grid, vct);      // interpolate Particles to Grid(Nodes)
  }
  EMf->communicateGhostP2G_Rho(vct);
  EMf->setRhoInitIons(grid, col);
  EMf->interpDensitiesN2C(vct, grid);       // calculate densities on centers from nodes
  #endif


  gridUpdated = false;

  clocks->stop(0);
  return 0;
}

void c_Solver::GatherMoments(int cycle) {

  col->setCurrent_cycle(cycle);

  if (col->getStaticField()) return;


  #ifdef __PROFILING__
  clocks->start(5);
  #endif
  EMf->setZeroDensities();                  // set to zero the densities

  #ifdef _CHARGE_FROM_CURRENT_
  EMf->setZeroRho(1);
  #else
  EMf->setZeroRho(0);
  #endif

  #ifdef __PROFILING__
  clocks->stop(5);
  #endif

  for (int i = 0; i < ns; i++)
    part[i].computeMoments(EMf, col,  grid, vct);      // interpolate Particles to Grid(Nodes)


  // Communicate everything:
  #ifdef __PROFILING__
  clocks->start(10);
  #endif
  EMf->communicateGhostP2G(vct);
  #ifdef __PROFILING__
  clocks->stop(10);
  #endif

  EMf->sumOverSpecies (vct, grid);
  EMf->interpolateCenterSpecies(grid, vct);
  EMf->timeAveragedRho(grid, vct, col->getPoissonMArho());

  EMf->timeAveragedDivE(grid, vct, col->getPoissonMAdiv());

  // OLD VERSION
  //if (col->getPoissonCorrection() == "yes") {
  //  EMf->timeAveragedRho(col->getPoissonMArho());
  //  EMf->timeAveragedDivE(grid, vct, col->getPoissonMAdiv());
  //}

}

/** Compute the charge, current and pressure densities. They are not needed for the 
 * calculation, only for the output */
void c_Solver::GatherMoments_extra() {
 if (!gridUpdated) {
    // Compute the charge density and the current of each specie 
    EMf->setZeroDensities();                  // set to zero the densities
    for (int i = 0; i < ns; i++)
      part[i].computeCurrent(EMf, grid, vct);      // interpolate Particles to Grid(Nodes)
  
    #ifndef _CHARGE_FROM_CURRENT_
    EMf->setZeroRho(0);                  // set to zero the densities
    for (int i = 0; i < ns; i++)
      part[i].computeCharge(EMf, grid, vct);      // interpolate Particles to Grid(Nodes)
  
    EMf->communicateGhostP2G_Rho(vct);
    #endif
    
    EMf->communicateGhostP2G_JP(vct);
    gridUpdated = true;
    
  }
}

void c_Solver::CalculateField(int cycle) {

  if (col->getStaticField()) return;

  MPI_Barrier(MPI_COMM_WORLD);

  #ifndef __ELECTROSTATIC__
    // Divergence cleanning
    if (col->getPoissonCorrection() == "yes" and (cycle % col->getPoissonFreq()) == 0) {
      #ifdef __WITH_PETSC__
      petscSolver_Poisson->solveE();
      #else
      if (myrank == 0) printf("WARNING: Poisson correction not available without PETSc\n");
      #endif
    }

    // MAXWELL'S SOLVER
    if (col->getLambdaDamping()=="piston")
      EMf->evolveLambda(vct, grid, col, piston);

    // Update external fields to n+1/2
    EMf->updateExternalFields(vct, grid, col, cycle); 

    // Update particle external forces to n+1/2
    EMf->updateParticleExternalForces(vct, grid, col, cycle); 


    // TODO: need to always include ExternalCurl?
    //if (col->getAddExternalCurlE())  EMf->updateEext(vct, grid, col);

    #ifdef __WITH_PETSC__
      petscSolver_Maxwell->solveE();
    #else
      EMf->calculateE(grid, vct, col);               // calculate the E field
    #endif
      EMf->calculateB(grid, vct, col);
    // Impose MHD Buffer Zone
    if (col->getCase()=="MHDUCLA" || col->getCase()=="AnnularHarris" || col->getCase()=="GEM" || col->getCase()=="Discontinuity" || col->getCase()=="ForceFree") {
      if (col->getLambdaField() == "yes")
        EMf->setMHDBufferZone(grid, vct, col);
    }

  #else
      //EMf->computeRhoINJ(); // compute rhon_inj = rhon - rhon_old
      #ifdef __WITH_PETSC__
      petscSolver_Poisson->solveE();
      #else
      if (myrank == 0) printf("WARNING: Poisson correction not available without PETSc\n");
      #endif
      EMf->electrostaticField(vct, col, grid);
  #endif

  // Compute the charge density as the divergence of the current
  #ifdef _CHARGE_FROM_CURRENT_
  //for (int i = 0; i < ns; i++)
    //part[i].computeCurrent(EMf, grid, vct);      // interpolate Particles to Grid(Nodes)
  EMf->chargeFromCurrent(grid, vct);
  #endif

  // Compute divergence of E and B and accessory variable
  EMf->timeAveragedDivE(grid, vct, col->getPoissonMAdiv());
  EMf->divergenceOfE(grid, vct, col->getPoissonMAres());
  //if (col->getChargeConserving()) mem_avail = part[0].correctPositionForDiv(grid, vct, EMf);
  //if (col->getChargeConserving() && ns>2) mem_avail = part[2].correctPositionForDiv(grid, vct, EMf);

  EMf->divergenceOfB(grid, vct);

  double dt = col->getDt();
  if (col->getTimeFile() != "none")
    EMf->updateReferenceStateFromFile(grid, col, vct, cycle * dt);
}

bool c_Solver::ParticlesMover(int cycle) {

  /*  -------------- */
  /*  Particle mover */
  /*  -------------- */

  #ifdef  __JDOTE_TEST__
    double totK0 = 0;
    for (int is = 0; is < ns; is++) {
      totK0 +=  part[is].getKe();
    }
  #endif 

  // move each species
#ifdef PC_MOVER
  for (int i = 0; i < ns; i++)  
  mem_avail = part[i].mover_PC_sub(grid, vct, EMf);
  for (int i = 0; i < TPns; i++)  
  mem_avail = testpart[i].mover_PC_sub(grid, vct, EMf);
#else
  if (col->getRelativistic()) {
    for (int i = 0; i < ns; i++) 
      mem_avail = part[i].updateVelocity_rel(col, grid, vct, EMf);
    for (int i = 0; i < TPns; i++) 
      mem_avail = testpart[i].updateVelocity_rel(col, grid, vct, EMf);
  }
  else {
    for (int i = 0; i < ns; i++) 
      mem_avail = part[i].updateVelocity(col, grid, vct, EMf);
    for (int i = 0; i < TPns; i++) 
      mem_avail = testpart[i].updateVelocity(col, grid, vct, EMf);
  }
  #ifdef  __JDOTE_TEST__
  double totK1 = 0;
  for (int i = 0; i < ns; i++) {
    part[i].computeCurrentBar(EMf, grid, vct); 
    totK1 +=  part[i].getKe();
  }
  double deltaK = totK1 - totK0;
  EMf->communicateGhostP2G_JP(vct);
  EMf->testJdotE(grid, deltaK);
  #endif

  for (int i = 0; i < ns; i++)  {
    mem_avail = part[i].updatePosition(grid, vct, EMf);
  }
  for (int i = 0; i < TPns; i++)  {
    mem_avail = testpart[i].updatePosition(grid, vct, EMf);
  }
#endif

  if (mem_avail < 0) {          // not enough memory space allocated for particles: stop the simulation
    if (myrank == 0) {
      cout << "*************************************************************" << endl;
      cout << "Simulation stopped. Not enough memory allocated for particles" << endl;
      cout << "*************************************************************" << endl;
    }
    return (true);              // exit from the time loop
  }

  // Gauss's law particle-position correction (Chen & Toth 2019, Sec. 2.3.2)
  if (col->getGaussCorrection() == "global" && mem_avail >= 0)
    mem_avail = GaussCorrectionGlobal(cycle);
  if (col->getGaussDiagnostic() > 0)
    GaussDiagnostic(cycle);

  // Update the values of the magnetic field in the nodes: n+1
  EMf->centers2nodesB(vct, grid, col);

  //-- /*-----------------------------------*/
  //-- /*  Update the lagrangian frame      */
  //-- /*-----------------------------------*/
  //-- if (col->getLagrangian() == 1) {
  //--   EMf->updateLagrangianFrame(vct, col);
  //--   for (int i=0; i<ns; i++) part[i].updateLagrangianFrame(vct);
  //-- }

  /* -------------------------------------- */
  /* Repopulate the buffer zone at the edge */
  /* -------------------------------------- */
  InjectBoundaryParticles(cycle);

  if (mem_avail < 0) {          // not enough memory space allocated for particles: stop the simulation
    if (myrank == 0) {
      cout << "*************************************************************" << endl;
      cout << "Simulation stopped. Not enough memory allocated for particles" << endl;
      cout << "*************************************************************" << endl;
    }
    return (true);              // exit from the time loop
  }

  gridUpdated = false;

  return (false);
}

void c_Solver::LagrangeUpdateCycleBeg(int cycle) {


  piston = piston - piston_velocity * col->getDt();
  if (piston < col->getLx() - col->getcoilSpacing()) {
    piston =  col->getLx() - col->getcoilSpacing();
    piston_velocity = 0.0;
  }
  piston = max(piston, col->getLx() - col->getcoilSpacing());

  if (col->getLagrangian() == 1 && cycle%col->get_itshift()==0 && cycle != first_cycle) {
    double dt     = col->getDt();
    double dx     = col->getDx();
    double dy     = col->getDy();
    double dz     = col->getDz();
    double u_bulk = col->getUbulk();
    double v_bulk = col->getVbulk();
    double w_bulk = col->getWbulk();
    double Lx     = col->getLx();
    double Ly     = col->getLy();
    double Lz     = col->getLz();

    int xdir = int(u_bulk/abs(u_bulk));
    int ydir = int(v_bulk/abs(v_bulk));
    int zdir = int(w_bulk/abs(w_bulk));

    xdir = u_bulk == 0.0 ? 0 : xdir;
    ydir = v_bulk == 0.0 ? 0 : ydir;
    zdir = w_bulk == 0.0 ? 0 : zdir;

    EMf->shiftFields(vct,xdir,ydir,zdir);
    for (int i=0; i<ns; i++) part[i].shiftParticles(grid,vct,EMf,i,xdir,ydir,zdir);

    if (myrank==0) {
      std::cout << " Moving from center: " << std::endl;
      std::cout << "        xc = " << x_center << std::endl;
      std::cout << "        yc = " << y_center << std::endl;
      std::cout << "        zc = " << z_center << std::endl;
    }
    x_center += xdir*dx;
    y_center += ydir*dy;
    z_center += zdir*dz;
    if (myrank==0) {
      std::cout << " to the new  center: " << std::endl;
      std::cout << "        xc = " << x_center << std::endl;
      std::cout << "        yc = " << y_center << std::endl;
      std::cout << "        zc = " << z_center << std::endl;
    }

    if (x_center<0.0) x_center+=Lx;
    if (x_center> Lx) x_center-=Lx;
    if (y_center<0.0) y_center+=Ly;
    if (y_center> Ly) y_center-=Ly;
    if (z_center<0.0) z_center+=Lz;
    if (z_center> Lz) z_center-=Lz;

    col->setx_center(x_center);
    col->sety_center(y_center);
    col->setz_center(z_center);

    EMf->setDipoleLagrange(vct,grid,col);
  }
}

void c_Solver::LagrangeUpdateCycleEnd(int cycle) {

  EMf->UpdateFext(cycle,vct);
  EMf->UpdateFzro(cycle,vct);

  if (col->getLagrangian() == 1 && col->getCase()=="Dipole") {

    double dt     = col->getDt();
    double u_bulk = col->getUbulk();
    double v_bulk = col->getVbulk();
    double w_bulk = col->getWbulk();
    double Lx     = col->getLx();
    double Ly     = col->getLy();
    double Lz     = col->getLz();

    x_center-=u_bulk*dt;
    y_center-=v_bulk*dt;
    z_center-=w_bulk*dt;

    if (x_center<0.0) x_center+=Lx;
    if (x_center> Lx) x_center-=Lx;
    if (y_center<0.0) y_center+=Ly;
    if (y_center> Ly) y_center-=Ly;
    if (z_center<0.0) z_center+=Lz;
    if (z_center> Lz) z_center-=Lz;

    col->setx_center(x_center);
    col->sety_center(y_center);
    col->setz_center(z_center);

    EMf->setDipoleLagrange(vct,grid,col);
  }

}

/** Gauss's law correction, Chen & Toth (2019) Sec. 2.3.2: deposit the charge of the pushed
 *  particles, solve eq. (36) for phi, displace the electrons (species with qom < 0) by eq. (45).
 *  Overwrites rhons/rhon; they are recomputed in GatherMoments and GatherMoments_extra. */
int c_Solver::GaussCorrectionGlobal(int cycle) {
  EMf->setZeroRho(0);
  for (int i = 0; i < ns; i++)
    part[i].computeCharge(EMf, grid, vct);
  EMf->communicateGhostP2G_Rho(vct);
  EMf->sumOverSpecies_Rho(vct);

  bool *isElectron = new bool[ns];
  for (int i = 0; i < ns; i++)
    isElectron[i] = (col->getQOM(i) < 0.0);

  EMf->gaussGlobalPhi(grid, vct, col, isElectron);

  int avail = 0;
  long long nclip = 0, nmoved = 0;
  for (int i = 0; i < ns; i++) {
    if (!isElectron[i]) continue;
    long long nc = 0;
    nmoved += part[i].getNOP();
    if (part[i].correctPositionGauss(grid, vct, EMf, col, nc) < 0) avail = -1;
    nclip += nc;
  }
  delete[]isElectron;

  long long loc[2] = {nclip, nmoved}, glob[2];
  MPI_Allreduce(loc, glob, 2, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (myrank == 0)
    printf("*** GAUSS CORRECTION *** displacement limited for %lld of %lld electrons\n", glob[0], glob[1]);

  return avail;
}

/** Diagnostic: Gauss's law residual with the final particle positions of this cycle.
 *  Overwrites rhons/rhon; they are recomputed in GatherMoments and GatherMoments_extra. */
void c_Solver::GaussDiagnostic(int cycle) {
  EMf->setZeroRho(0);
  for (int i = 0; i < ns; i++)
    part[i].computeCharge(EMf, grid, vct);
  EMf->communicateGhostP2G_Rho(vct);
  EMf->sumOverSpecies_Rho(vct);
  EMf->writeGaussResidual(grid, vct, col, cycle, cycle % col->getGaussDiagnostic() == 0);
}

void c_Solver::InjectBoundaryParticles(int cycle) {

  // Charge density for Poisson correction: before injection
  // ALWAYS FROM THE PARTICLES

#ifndef __ELECTROSTATIC__
  if (col->getPoissonCorrection() == "yes") {
    EMf->setZeroRho(0);
    for (int i = 0; i < ns; i++)
      part[i].computeCharge(EMf, grid, vct);

    EMf->communicateGhostP2G_Rho(vct);
    EMf->sumOverSpecies_Rho(vct);
    EMf->copyCharge(); // Copy rhon to rhon_old
  }
#endif

  int np0[ns];


  int *Ninj = new int[ns];
  double Qinj[ns];
  double tKinj = 0;
  int tNinj = 0;
  const double ExtraNP = col->getFac_maxNP();
  for (int i=0; i < ns; i++) {
    if (col->getRHOinject(i) == -1) {
      Ninj[i] = ExtraNP*Np_init[i] - part[i].getTotalNumPart();
      Qinj[i] = ExtraNP*Qp_init[i] - part[i].getTotalCharge();
      tKinj += Ke_init[i] - part[i].getKe();
      tNinj += (Ninj[i] < 0 ? 0 : Ninj[i]);
    }
  }



  for (int i=0; i < ns; i++) {
    // DELETE PARTICLES
    if (col->getLambdaRemoval()=="yes") {
      if (myrank == 0)
        cout << " PARTICLE REMOVAL Species " << i<< " From Lambda region" << endl ;
      Qremoved[i] = part[i].deleteParticlesLambda(grid, vct, EMf);
    } else if (col->getLambdaRemoval()=="bounce") {
      if (myrank == 0)
        cout << " PARTICLE Bounce Species " << i<< " From Lambda region" << endl ;
      part[i].bounceParticlesLambda(grid, vct, EMf, col->getx_center(),col->gety_center(),col->getz_center());
    }
      // Apply piston [for now only coded along x, coming from the right]
      // Constant piston speed given by Vinj.
      // The piston stops at distance delta from the right boundary
     else if (col->getLambdaRemoval()=="piston") {
      if (myrank == 0)
        cout<< " PARTICLE Bounce Species " << i<<  "Bouncing right of "<<  piston << "  With speed =" << piston_velocity << endl;

      part[i].bounceParticlesPiston(grid, vct, EMf, piston,col->getLy(),col->getLz(), piston_velocity);

    }


    if (col->getCase()=="TwoCoils") {
      double dst_2 = col->getcoilSpacing()/2.0;
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),col->gety_center()+dst_2,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),col->gety_center()-dst_2,col->getz_center());
      if (col->getDeltaBCtype() == 0) {
        part[i].deleteParticlesOutsideSphere(EMf, col->getDelta(),col->getx_center(),col->gety_center(),col->getz_center());
      } else if (col->getDeltaBCtype() == 1) {
        part[i].ReturnToCenterCircle(col->getDelta());
      }
    } else if (col->getCase()=="SixCoils") {
      if (col->getDeltaBCtype() == 0) {
        Qremoved[i] = part[i].deleteParticlesOutsideSphere(EMf, col->getDelta(),col->getx_center(),col->gety_center(),col->getz_center());
      } else if (col->getDeltaBCtype() == 1) {
        Qremoved[i] = part[i].ReturnToCenterCircle(col->getDelta());
      }

    } else if (col->getCase()=="PicketFence" || col->getCase()=="InfinityMirror" ) {
      if (col->getDeltaBCtype() == 0) {
        part[i].deleteParticlesOuterCylinderY(EMf, col->getDelta(), col->getx_center(), col->getz_center());
      } else if (col->getDeltaBCtype() == 1) {
        part[i].reflectParticlesOuterCylinderY(EMf, col->getDelta(), col->getx_center(), col->getz_center());

      }
      // 4 coils
      //double dst = col->getLy()/8.0;
      //double yc1 = dst;
      //double yc2 = 3*dst;
      //double yc3 = 5*dst;
      //double yc4 = 7*dst;
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc1,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc2,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc3,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc4,col->getz_center());

      // 5 coils
      //double dst = col->getLy()/4.0;
      //double yc1 = 0;
      //double yc2 = dst;
      //double yc3 = 2*dst;
      //double yc4 = 3*dst;
      //double yc5 = 4*dst;
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc1,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc2,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc3,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc4,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc5,col->getz_center());

      // 3 coils
      //double dst = col->getLy()/2.0;
      //double yc1 = 0;
      //double yc2 = dst;
      //double yc3 = 2*dst;
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc1,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc2,col->getz_center());
      //part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc3,col->getz_center());

    } else if (col->getCase()=="ClosedPicketFence" || col->getCase()=="ClosedMirror") {
      if (col->getDeltaBCtype() == 0) {
        part[i].deleteParticlesOutsideSphere(EMf, col->getDelta(),col->getx_center(),col->gety_center(),col->getz_center());
      } else if (col->getDeltaBCtype() == 1) {
        part[i].ReturnToCenterCircle(col->getDelta());
      }
      // 6 coils
      double dst = col->getLy()/8.0;
      double yc1 = 1*dst;
      double yc2 = 2*dst;
      double yc3 = 3*dst;
      double yc4 = 4*dst;
      double yc5 = 5*dst;
      double yc6 = 6*dst;
      double yc7 = 7*dst;
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD()/4, col->getcoilThickness(), col->getx_center(),yc1,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD()/2, col->getcoilThickness(), col->getx_center(),yc2,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc3,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc4,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),yc5,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD()/2, col->getcoilThickness(), col->getx_center(),yc6,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD()/4, col->getcoilThickness(), col->getx_center(),yc7,col->getz_center());

    } else if (col->getCase()=="Mirror") {
      if (col->getDeltaBCtype() == 0) {
        part[i].deleteParticlesOutsideSphere(EMf, col->getDelta(),col->getx_center(),col->gety_center(),col->getz_center());
      } else if (col->getDeltaBCtype() == 1) {
        part[i].ReturnToCenterCircle(col->getDelta());
      }
      double dst_2 = col->getcoilSpacing()/2.0;
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),col->gety_center()+dst_2,col->getz_center());
      part[i].deleteParticlesInsideTorus_XZ(EMf, col->getcoilD(), col->getcoilThickness(), col->getx_center(),col->gety_center()-dst_2,col->getz_center());

    } else if (col->getCase()=="Dipole") {
      // if (cycle == 0) part[i].deleteParticlesInsideSphere(EMf, 3*col->getL_square(),col->getx_center(),col->gety_center(),col->getz_center());
      // if (cycle == 0) part[i].deleteParticlesInsideBox(EMf, 5*col->getDx(), (4/5)*col->getLx(), 5*col->getDy(), col->getLy()-5*col->getDy(), 5*col->getDz(), col->getLz()-5*col->getDz());
      Qremoved[i] = part[i].deleteParticlesInsideSphere(EMf, 0.9*col->getL_square(),col->getx_center(),col->gety_center(),col->getz_center());
      // if (cycle == 0) Qremoved[i] = part[i].deleteParticlesInsideSphere(EMf, col->getL_square(),col->getx_center(),col->gety_center(),col->getz_center());
      //else {
      // part[i].bounceParticlesOnSphere(EMf, col->getL_square(),col->getx_center(),col->gety_center(),col->getz_center());
      // Qremoved[i] = part[i].deleteParticlesInsideSphere(EMf, col->getL_square(),col->getx_center(),col->gety_center(),col->getz_center());
      //}
      // else part[i].applyDragInsideSphere(grid, vct, col->getL_square(),col->getx_center(),col->gety_center(),col->getz_center());
    } else if (col->getInnerObject()=="Sphere" || col->getCase()=="ObjectCharging") {
      Qremoved[i] = part[i].deleteParticlesInsideSphere(EMf, col->getL_square(),col->getx_center(),col->gety_center(),col->getz_center());
    } else if (col->getCase()=="testSheet") {
      Qremoved[i] = part[i].deleteParticlesOuterFrame(EMf, col->getDelta()/col->getDx(), 0, 0);
    }
  }

  delete[]Ninj;

  // Potential grids:
  for (int i=0; i<ns; i++) part[i].deleteParticlesCrossCylinderProb(grid,EMf,vct,col);


  for (int i=0; i < ns; i++) {
    // INJECT PARTICLES
    np0[i] = part[i].getNOP();
    // Repopulate the cells at the boundaries
    if (col->getCase()=="Dipole" ) {
      if (col->getRHOinject(i)>0.0) {
        if (cycle%col->get_injcycle()==0) mem_avail = part[i].particle_repopulator(grid,vct,EMf,i);
      }
      // Repopulate the cells at the boundaries
    }
    // Inject particles accordingly to the values in the input file (see Documentation/SchemeInjection.pdf)
    else if (col->getCase()=="TwoCoils" || col->getCase()=="SixCoils" || col->getCase()=="PicketFence" || col->getCase()=="ClosedPicketFence" || col->getCase()=="ClosedMirror" || col->getCase()=="testSheet" ) {
      if ((freqInj[i] > 0) && (cycle > 0) && ((cycle-1) % freqInj[i] == 0) && (col->getRHOinject(i) != 0.0)) {
        if (col->getRHOinject(i) == -1) {
          double facV = 0;;
          double Kinj = 0;
          if (col->getNP_inj(i) != -1) {
            Ninj[i] = col->getNP_inj(i);
            Qinj[i] = col->getQP_inj(i);
            facV = -1; // Injection with the same KE as given by uth_inj, vth_inj, wth_inj
          } else {
            double facNPinj = col->getFac_injNP();
            if (Ninj[i] > (int)(facNPinj*Np_init[i])) Ninj[i] = (int)(facNPinj*Np_init[i]);
            if (Qinj[i]/col->getQOM(i) > (facNPinj*Qp_init[i]/col->getQOM(i))) Qinj[i] = (facNPinj*Qp_init[i]);
            Kinj = (Ninj == 0 ? 0 : tKinj/tNinj);
          }
          if (col->getPartInj() == "mono") {
            part[i].inject_mono_balance(grid,EMf,vct,col, Qinj[i], Kinj, Ninj[i], facV);
          } else {
            part[i].inject_maxwell_balance(grid,EMf,vct,col, Qinj[i], Kinj, Ninj[i], facV);
          }

          if (myrank == 0) {
            char name[256];
            sprintf(name,"%s/Injection_%d.txt", SaveDirName.c_str(), i);
            FILE* fd = fopen(name,"a");
            fprintf(fd,"%6d %4d %13.6e %13.6e %13.6e\n", cycle, Ninj[i], Qinj[i], Kinj, facV);
            fclose(fd);
          }
        } else {
          if (col->getCase()=="PicketFence" || col->getCase()=="InfinityMirror") {
            if (col->getPartInj() == "mono") part[i].inject_mono_cylinderY(grid,EMf,vct,col);
            else part[i].inject_maxwell_cylinderY(grid,EMf,vct,col);  // generated maxwellian in a box
          } else if (col->getCase()=="ClosedPicketFence" || col->getCase()=="ClosedMirror") {
            if (col->getPartInj() == "mono") part[i].inject_mono_sphere(grid,EMf,vct, col->getL_square_inj(i), col->getx_center_inj(i), col->gety_center_inj(i), col->getz_center_inj(i),
                col->getU0_inj(i), col->getV0_inj(i), col->getW0_inj(i),
                col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));
            else part[i].inject_maxwell_sphere(grid,EMf,vct,
                col->getL_square_inj(i), col->getx_center_inj(i), col->gety_center_inj(i), col->getz_center_inj(i),
                col->getU0_inj(i), col->getV0_inj(i), col->getW0_inj(i),
                col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));

          } else {
            if (col->getPartInj() == "mono") {
              part[i].inject_mono_sphere(grid,EMf,vct, col->getL_square_inj(i), col->getx_center_inj(i), col->gety_center_inj(i), col->getz_center_inj(i),
                  col->getU0_inj(i), col->getV0_inj(i), col->getW0_inj(i),
                  col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));
              if (col->getSecondInjector())
                part[i].inject_mono_sphere(grid,EMf,vct, col->getL_square_inj2(i), col->getx_center_inj2(i), col->gety_center_inj2(i), col->getz_center_inj2(i),
                    col->getU0_inj2(i), col->getV0_inj2(i), col->getW0_inj2(i),
                    col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));

            } else {
              part[i].inject_maxwell_sphere(grid,EMf,vct,
                  col->getL_square_inj(i), col->getx_center_inj(i), col->gety_center_inj(i), col->getz_center_inj(i),
                  col->getU0_inj(i), col->getV0_inj(i), col->getW0_inj(i),
                  col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));
              if (col->getSecondInjector())
                part[i].inject_maxwell_sphere(grid,EMf,vct, col->getL_square_inj2(i), col->getx_center_inj2(i), col->gety_center_inj2(i), col->getz_center_inj2(i),
                    col->getU0_inj2(i), col->getV0_inj2(i), col->getW0_inj2(i),
                    col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));
            }
          }
        }
      }
    } else if (col->getCase()=="Mirror") {
      if ((freqInj[i] > 0) && (cycle > 0) && ((cycle-1) % freqInj[i] == 0) && (col->getRHOinject(i)>0.0)) {
        if (col->getPartInj() == "mono")
          part[i].inject_mono_sphere(grid,EMf,vct, col->getL_square_inj(i), col->getx_center_inj(i), col->gety_center_inj(i), col->getz_center_inj(i),
              col->getU0_inj(i), col->getV0_inj(i), col->getW0_inj(i),
              col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));
        else
          part[i].inject_maxwell_sphere(grid,EMf,vct,
              col->getL_square_inj(i), col->getx_center_inj(i), col->gety_center_inj(i), col->getz_center_inj(i),
              col->getU0_inj(i), col->getV0_inj(i), col->getW0_inj(i),
              col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));
      }
    }
    else {//(col->getCase()=="MHDUCLA" || col->getCase()=="AnnularHarris" || col->getCase()=="GEM" || col->getCase()=="Discontinuity" || col->getCase()=="ForceFree" || col->getCase()=="GEMNoVelShear" ) {
          if (col->getRHOinject(i)>0.0) {
            if (col->getLambdaRepopulator()=="yes")
              mem_avail = part[i].particle_repopulator_Lambda(grid,vct,EMf,i);

            mem_avail = part[i].particle_repopulator_rs(grid,vct,EMf,i);
          }

          if ((col->getPartInj() == "CME") && (cycle < col->getCycleStopInject()))
          {
            if (myrank==0)
                  std::cout << " CME Injection: " <<col->getPartInj() << " species: "<<i <<std::endl;

            part[i].inject_maxwell_sphere(grid,EMf,vct,
                col->getL_square_inj(i), col->getx_center_inj(i), col->gety_center_inj(i), col->getz_center_inj(i),
                col->getU0_inj(i), col->getV0_inj(i), col->getW0_inj(i),
                col->getUth_inj(i), col->getVth_inj(i), col->getWth_inj(i));
          }
        }
  }

  // Charge density for Poisson correction: After injection and before removal
  // ALWAYS FROM THE PARTICLES
#ifndef __ELECTROSTATIC__
  if (col->getPoissonCorrection() == "yes") {
    EMf->setZeroRho(0);
    for (int i = 0; i < ns; i++)
      part[i].computeCharge(EMf, grid, vct);

    EMf->communicateGhostP2G_Rho(vct);
    EMf->sumOverSpecies_Rho(vct);
    EMf->computeRhoINJ(); // compute rhon_inj = rhon - rhon_old
  }
#endif

  // Fix the kinetic energy of species (it is done locally)
  if (col->getSameKineticEnergy() == "yes") {
    if (myrank== 0) printf("ALL SPECIES WITH THE SAME KINETIC ENERGY: Fixing velocities\n");
    long long np1 = part[0].getNOP();
    double Kref = part[0].getLocalKe(np0[0], np1);
    for (int i=1; i<ns; i++) {
      if ((freqInj[i] > 0) && (cycle > 0) && ((cycle-1) % freqInj[i] == 0) && (col->getRHOinject(0)>0.0)) {
        if (col->getRHOinject(i)>0.0) {
          long long np1 = part[i].getNOP();
          if (np1 > np0[i]) {
            double K = part[i].getLocalKe(np0[i], np1);
            part[i].fixKineticEnergy(Kref, K, np0[i], np1, 100.0);
          }
        }
      }
    }
  }
#ifdef __ELECTROSTATIC__
  EMf->computeRhoINJ(); // compute rhon_inj = rhon - rhon_old
#endif
}

void c_Solver::WriteRestart(int cycle) {

  if (cycle % restart_cycle == 0 && cycle != first_cycle) {
    if (myrank == 0) 
      cout << " WARNING: Restart writing not implemented." << endl ;
  }
}

void c_Solver::WriteVirtual(int cycle) {

  if (virtual_cycle>0 && cycle %virtual_cycle == 0 ) {
  float time_counter = cycle;
  float trace_counter = 0.0;
  float outta = 0.0;
    ofstream my_file(cqsat.c_str(),ofstream::app | ofstream::binary );
                 for (int isat=0; isat < nsatx; isat++)
                   for (int jsat=0; jsat < nsaty; jsat++)
                     for (int ksat=0; ksat < nsatz; ksat++) {
                     int index1 = 1+isat*nx0/nsatx+nx0/nsatx/2;
                     int index2 = 1+jsat*ny0/nsaty+ny0/nsaty/2;
                      int index3 = 1+ksat*nz0/nsatz+nz0/nsatz/2;
                         trace_counter = trace_counter +1.0;
                       my_file.write((char*)&time_counter,sizeof(float));
                       my_file.write((char*)&trace_counter,sizeof(float));
                       //my_file << time_counter << "\t" <<trace_counter << "\t";

                       outta = EMf->getBx(index1,index2,index3);
                       my_file.write((char*)&outta,sizeof(float));
                       //my_file << outta << "\t";
                       outta = EMf->getBy(index1,index2,index3);
                       my_file.write((char*)&outta,sizeof(float));
                       //my_file << outta << "\t";
                       outta = EMf->getBz(index1,index2,index3);
                       my_file.write((char*)&outta,sizeof(float));
                       //my_file << outta << "\t";

                       outta = EMf->getEx(index1,index2,index3);
                       my_file.write((char*)&outta,sizeof(float));
                       //my_file << outta << "\t";
                       outta = EMf->getEy(index1,index2,index3);
                       my_file.write((char*)&outta,sizeof(float));
                       //my_file << outta << "\t";
                       outta = EMf->getEz(index1,index2,index3);
                       my_file.write((char*)&outta,sizeof(float));
                       //my_file << outta << "\t";

                       for (int is=0;is<2; is++) {
                         outta = EMf->getRHOns(index1,index2,index3,is);
                         if (ns>3)outta += EMf->getRHOns(index1,index2,index3,is+2);
                         my_file.write((char*)&outta,sizeof(float));
                         //my_file << outta << "\t";
                         outta = EMf->getJxs(index1,index2,index3,is);
                         if (ns>3)outta += EMf->getJxs(index1,index2,index3,is+2);
                         my_file.write((char*)&outta,sizeof(float));
                         //my_file << outta << "\t";
                         outta = EMf->getJys(index1,index2,index3,is);
                         if (ns>3)outta += EMf->getJys(index1,index2,index3,is+2);
                         my_file.write((char*)&outta,sizeof(float));
                         //my_file << outta << "\t";
                         outta = EMf->getJzs(index1,index2,index3,is);
                         if (ns>3)outta += EMf->getJzs(index1,index2,index3,is+2);
                         my_file.write((char*)&outta,sizeof(float));
                         //my_file << outta << "\t"
                       }
                       //my_file  << endl;
                     }
               my_file.close();
  }
}
void c_Solver::WriteConserved(int cycle) {
//  if (cycle == first_cycle) {
//  return;
//  }

  if (probes->getNP() > 0) {
    GatherMoments_extra();
    probes->setValues(EMf);
    if (cycle == LastCycle()) probes->writeFiles();
  }


  if (cycle == first_cycle) {

    totEn0 = EMf->getEenergy() + EMf->getBintenergy() + EMf->getEenergyRemoved(false);
    for (int is = 0; is < ns; is++) {
      totEn0 +=  part[is].getKe();
      totEn0 += part[is].getKremoved();
    }
    if (myrank == 0) {
      FILE* fd = fopen(cq.c_str(),"a");
      fprintf(fd,"# 1 -> Cycle\n"
                 "# 2 -> Total internal energy: sum(B_plasma*B_plasma) + sum(E_plasma*E_plasma) + sum(K_part)\n"
                 "# 3 -> Variation of total internal energy\n"
                 "# 4 -> Electric energy: sum(E_plasma*E_plasma)\n"
                 "# 5 -> Local magnetic energy: sum(B_total*B_total) - sum(B_extern*B_extern)\n"
                 "# 6 -> Kinetic energy (currently in the domain)\n"
                 "# 7 -> Momentum\n"
                 "# 8 -> Total magnetic energy: sum(B_total*B_total)\n"
                 "# 9 -> Internal magnetic energy: sum(B_local*B_local)\n"
                 "# 10-> Kinetic energy removed\n"
                 "# 11-> Electric energy removed\n"
                 "# 12-> Number of particles of species 0\n"
                 "# 13-> Total charge of species 0\n"
                 "# 14-> Kinetic energy of species 0\n"
                 "#(15-> Number of particles of species 1)\n"
                 "#(16-> Total charge of species 1)\n"
                 "#(17-> Kinetic energy of species 1)\n"
                 "#(...)\n");
      fprintf(fd,"# 1        2           3           4           5           6           7           8           9           10        11        12    \n"
                 "#----------------------------------------------------------------------------------------------------------------------------------------------------------------------\n");
      fclose(fd);
    }

  }

  // write the conserved quantities
  if (col->getDiagnosticsOutputCycle() > 0 && cycle % col->getDiagnosticsOutputCycle() == 0) {
    // Check the memory usage
    check_mem_usage();

    Eenergy = EMf->getEenergy();
    double ExtBenergy = EMf->getBextenergy();
    double IntBenergy = EMf->getBintenergy();
    Benergy = EMf->getBtotenergy();
    double EenRem  = EMf->getEenergyRemoved(true);

    TOTenergy = 0.0;
    TOTmomentum = 0.0;
    double Kr= 0;
    long long nop[ns];
    double tq[ns];
    for (int is = 0; is < ns; is++) {
      Ke[is] = part[is].getKe();
      double lKr = part[is].getKremoved();
      Kr     += lKr;
      TOTenergy += Ke[is] + lKr;
      momentum[is] = part[is].getP();
      TOTmomentum += momentum[is];
      nop[is] = part[is].getTotalNumPart();
      tq[is]  = part[is].getTotalCharge();
    }
    if (myrank == 0) {
      FILE* fd = fopen(cq.c_str(),"a");
      fprintf(fd,"%5d %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e"
                ,cycle
                ,(EenRem + Eenergy + IntBenergy + TOTenergy), fabs((EenRem + Eenergy + IntBenergy + TOTenergy) - totEn0)
                ,Eenergy , Benergy-ExtBenergy, TOTenergy-Kr
                ,TOTmomentum
                ,Benergy
                ,IntBenergy
                ,Kr
                ,EenRem
                );
      for (int is = 0; is < ns; is++) fprintf(fd," %7ld %.15e %.15e", nop[is], tq[is], Ke[is]);
      fprintf(fd,"\n");

      fclose(fd);
    }
  }
}


void c_Solver::WriteOutput(int cycle) {

  // Go to the Eulerian frame 
  if (col->getLagrangian() == 1) {
    if (col->getFieldOutputCycle() != 0) {
      if (cycle == first_cycle || cycle%(col->getFieldOutputCycle())==0) {
        EMf->setLagrangianFrame(vct, grid, col, false);
        for (int i = 0; i < ns; i++) part[i].setLagrangianFrame(false);
      }
    }
  }

  //if (col->getFieldOutputCycle() != 0)
    //    if (cycle == first_cycle || cycle%(col->getFieldOutputCycle())==0)
  GatherMoments_extra();

  // Burst output: write fields in the last BurstOutput cycles before each FieldOutputCycle
  int foc = col->getFieldOutputCycle();
  int burst = col->getBurstOutput();
  bool isFieldOutput = (foc != 0) && (cycle % foc == 0 ||
                       (burst > 0 && foc > burst && (cycle % foc) >= (foc - burst)));

  if (col->getWriteMethod() == "ascii") {
    if (!isFieldOutput) return;
    char place[128];
    const char* dirtxt = SaveDirName.c_str();
    sprintf(place,"%s/filedsProc%02d_%06d.txt",dirtxt, myrank, cycle);
    FILE *fd = fopen(place,"w");
    double ***Ex = EMf->getEx();
    double ***Ey = EMf->getEy();
    double ***Ez = EMf->getEz();
    double ***Bx = EMf->getBx();
    double ***By = EMf->getBy();
    double ***Bz = EMf->getBz();
    double ***Jxh= EMf->getJxh();
    double ***Jyh= EMf->getJyh();
    double ***Jzh= EMf->getJzh();
    double ***Jx_ext= EMf->getJx_ext();
    double ***Jy_ext= EMf->getJy_ext();
    double ***Jz_ext= EMf->getJz_ext();
    double ***rhon = EMf->getRHOn();
    int nxn = grid->getNXN();
    int nyn = grid->getNYN();
    int nzn = grid->getNZN();

    if (col->getCase() == "Bessel1D") {
      double Kx = ZERO_J1/col->getLx();
      double dt = col->getDt();
      double omega = Kx;
      double t = dt*cycle;
      double totErr = 0;
      static double sumTotErr = 0;
      fprintf(fd,"# 1,2,3   : x, y, z \n"
                 "# 4,5,6   : Ex, Ey, Ez\n"
                 "# 7,8,9   : Bx, By, Bz\n"
                 "# 10,11,12: Ex, Ey, Ez (Analytical solution)\n"
                 "# 13,14,15: Bx, By, Bz (Analytical solution)\n"
                 "# 16,17,18: error Ex, Ey, Ez \n"
                 "# 19,20,21: error Bx, By, Bz \n"
             );
      for (int i=1; i<nxn-1; i++) 
        for (int j=1; j<nyn-1; j++) 
          for (int k=1; k<nzn-1; k++) {
            double x = grid->getXN(i,j,k);
            double y = grid->getYN(i,j,k);
            double z = grid->getZN(i,j,k);
            double feX = 0;
            double feY = 0;
            double feZ = -besselJ(1, x*Kx)*cos(t*omega); 
            double fbX = 0;
            double fbY = -besselJ(0, x*Kx)*sin(t*omega)*Kx/omega;
            double fbZ = 0;
            double errEx = fabs(Ex[i][j][k] - feX);
            double errEy = fabs(Ey[i][j][k] - feY);
            double errEz = fabs(Ez[i][j][k] - feZ);
            double errBx = fabs(Bx[i][j][k] - fbX);
            double errBy = fabs(By[i][j][k] - fbY);
            double errBz = fabs(Bz[i][j][k] - fbZ);
           
            totErr += errEx + errEy + errEz + errBx + errBy + errBz;
            fprintf(fd,"%8.4f %8.4f %8.4f   %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e\n"
                      ,x,y,z
                      ,Ex[i][j][k],  Ey[i][j][k],  Ez[i][j][k]
                      ,Bx[i][j][k],  By[i][j][k],  Bz[i][j][k]
                      ,feX, feY, feZ, fbX, fbY, fbZ
                      ,errEx, errEy, errEz, errBx, errBy, errBz);
          }
      totErr /= (nxn-2)*(nyn-2)*(nzn-2);
      sumTotErr += totErr;
      if (cycle == LastCycle()) fprintf(stderr,"%3d  %13.6e  %13.6e \n", cycle, totErr, sumTotErr/cycle);

    }
    else if (col->getCase() == "Bessel2D") {
      double Kx = ZERO_J1/col->getLx();
      double Ky = 2*M_PI/col->getLy();
      double dt = col->getDt();
      double omega = sqrt(Ky*Ky + Kx*Kx);
      double t = dt*cycle;
      double totErr = 0;
      static double sumTotErr = 0;
      fprintf(fd,"# 1,2,3   : x, y, z \n"
                 "# 4,5,6   : Ex, Ey, Ez\n"
                 "# 7,8,9   : Bx, By, Bz\n"
                 "# 10,11,12: Ex, Ey, Ez (Analytical solution)\n"
                 "# 13,14,15: Bx, By, Bz (Analytical solution)\n"
                 "# 16,17,18: error Ex, Ey, Ez \n"
                 "# 19,20,21: error Bx, By, Bz \n"
             );
      for (int i=1; i<nxn-1; i++) 
        for (int j=1; j<nyn-1; j++) 
          for (int k=1; k<nzn-1; k++) {
            double x = grid->getXN(i,j,k);
            double y = grid->getYN(i,j,k);
            double z = grid->getZN(i,j,k);
            double feX = 0;
            double feY = 0;
            double feZ = -sin(y*Ky)*besselJ(1, x*Kx)*cos(t*omega); 
            double fbX =  cos(y*Ky)*besselJ(1, x*Kx)*sin(t*omega)*Ky/omega;
            double fbY = -sin(y*Ky)*besselJ(0, x*Kx)*sin(t*omega)*Kx/omega;
            double fbZ = 0;
            double errEx = fabs(Ex[i][j][k] - feX);
            double errEy = fabs(Ey[i][j][k] - feY);
            double errEz = fabs(Ez[i][j][k] - feZ);
            double errBx = fabs(Bx[i][j][k] - fbX);
            double errBy = fabs(By[i][j][k] - fbY);
            double errBz = fabs(Bz[i][j][k] - fbZ);
           
            totErr += errEx + errEy + errEz + errBx + errBy + errBz;
            fprintf(fd,"%8.4f %8.4f %8.4f   %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e\n"
                      ,x,y,z
                      ,Ex[i][j][k],  Ey[i][j][k],  Ez[i][j][k]
                      ,Bx[i][j][k],  By[i][j][k],  Bz[i][j][k]
                      ,feX, feY, feZ, fbX, fbY, fbZ
                      ,errEx, errEy, errEz, errBx, errBy, errBz);
          }
      totErr /= (nxn-2)*(nyn-2)*(nzn-2);
      sumTotErr += totErr;
      if (cycle == LastCycle()) fprintf(stderr,"%3d  %13.6e  %13.6e \n", cycle, totErr, sumTotErr/cycle);

    }
    else if (col->getCase() == "TEmode") {
      double Kr = ZERO_J1/col->getLx();
      double Kz = 2*M_PI/col->getLy();
      double dt = col->getDt();
      double omega = sqrt(Kz*Kz + Kr*Kr);
      double t = dt*cycle;
      double totErr = 0;
      static double sumTotErr = 0;
      fprintf(fd,"# 1,2,3   : x, y, z \n"
                 "# 4,5,6   : Ex, Ey, Ez\n"
                 "# 7,8,9   : Bx, By, Bz\n"
                 "# 10,11,12: Ex, Ey, Ez (Analytical solution)\n"
                 "# 13,14,15: Bx, By, Bz (Analytical solution)\n"
                 "# 16,17,18: error Ex, Ey, Ez \n"
                 "# 19,20,21: error Bx, By, Bz \n"
             );
      for (int i=1; i<nxn-1; i++) 
        for (int j=1; j<nyn-1; j++) 
          for (int k=1; k<nzn-1; k++) {
            double x = grid->getXN(i,j,k);
            double y = grid->getYN(i,j,k);
            double z = grid->getZN(i,j,k);
            double feX = 0;
            double feY = 0;
            double feZ = -(omega/Kr)*besselJ(1, x*Kr)*sin(y*Kz-omega*t);
            double fbX = (Kz/Kr)*besselJ(1, x*Kr)*sin(y*Kz-omega*t);
            double fbY = besselJ(0, x*Kr)*cos(y*Kz-omega*t);
            double fbZ = 0;
            feZ *= -1; // theta = -z
            double errEx = fabs(Ex[i][j][k] - feX);
            double errEy = fabs(Ey[i][j][k] - feY);
            double errEz = fabs(Ez[i][j][k] - feZ);
            double errBx = fabs(Bx[i][j][k] - fbX);
            double errBy = fabs(By[i][j][k] - fbY);
            double errBz = fabs(Bz[i][j][k] - fbZ);
           
            totErr += errEx + errEy + errEz + errBx + errBy + errBz;
            fprintf(fd,"%8.4f %8.4f %8.4f   %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e\n"
                      ,x,y,z
                      ,Ex[i][j][k],  Ey[i][j][k],  Ez[i][j][k]
                      ,Bx[i][j][k],  By[i][j][k],  Bz[i][j][k]
                      ,feX, feY, feZ, fbX, fbY, fbZ
                      ,errEx, errEy, errEz, errBx, errBy, errBz);
          }
      totErr /= (nxn-2)*(nyn-2)*(nzn-2);
      sumTotErr += totErr;
      if (cycle == LastCycle()) fprintf(stderr,"%3d  %13.6e  %13.6e \n", cycle, totErr, sumTotErr/cycle);

    }
    else if (col->getCase() == "TMmode") {
      double Kr = ZERO_J0/col->getLx();
      double Kz = 2*M_PI/col->getLy();
      double dt = col->getDt();
      double omega = sqrt(Kz*Kz + Kr*Kr);
      double t = dt*cycle;
      double totErr = 0;
      static double sumTotErr = 0;
      fprintf(fd,"# 1,2,3   : x, y, z \n"
                 "# 4,5,6   : Ex, Ey, Ez\n"
                 "# 7,8,9   : Bx, By, Bz\n"
                 "# 10,11,12: Ex, Ey, Ez (Analytical solution)\n"
                 "# 13,14,15: Bx, By, Bz (Analytical solution)\n"
                 "# 16,17,18: error Ex, Ey, Ez \n"
                 "# 19,20,21: error Bx, By, Bz \n"
             );
      for (int i=1; i<nxn-1; i++) 
        for (int j=1; j<nyn-1; j++) 
          for (int k=1; k<nzn-1; k++) {
            double x = grid->getXN(i,j,k);
            double y = grid->getYN(i,j,k);
            double z = grid->getZN(i,j,k);
            double feX = Kz*besselJ(1, x*Kr)*sin(Kz*y - omega*t);
            double feY = besselJ(0, x*Kr)*cos(Kz*y - omega*t);
            double feZ = 0;
            double fbX = 0;
            double fbY = 0;
            double fbZ = omega*besselJ(1, x*Kr)*sin(Kz*y - omega*t);
            fbZ *= -1;
            double errEx = fabs(Ex[i][j][k] - feX);
            double errEy = fabs(Ey[i][j][k] - feY);
            double errEz = fabs(Ez[i][j][k] - feZ);
            double errBx = fabs(Bx[i][j][k] - fbX);
            double errBy = fabs(By[i][j][k] - fbY);
            double errBz = fabs(Bz[i][j][k] - fbZ);
           
            totErr += errEx + errEy + errEz + errBx + errBy + errBz;
            fprintf(fd,"%8.4f %8.4f %8.4f   %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e\n"
                      ,x,y,z
                      ,Ex[i][j][k],  Ey[i][j][k],  Ez[i][j][k]
                      ,Bx[i][j][k],  By[i][j][k],  Bz[i][j][k]
                      ,feX, feY, feZ, fbX, fbY, fbZ
                      ,errEx, errEy, errEz, errBx, errBy, errBz);
          }
      totErr /= (nxn-2)*(nyn-2)*(nzn-2);
      sumTotErr += totErr;
      if (cycle == LastCycle()) fprintf(stderr,"%3d  %13.6e  %13.6e \n", cycle, totErr, sumTotErr/cycle);


    }
    else {
      for (int i=1; i<nxn-1; i++) 
        for (int j=1; j<nyn-1; j++) 
          for (int k=1; k<nzn-1; k++) {
            double x = grid->getXN(i,j,k);
            double y = grid->getYN(i,j,k);
            double z = grid->getZN(i,j,k);
            fprintf(fd,"%8.4f %8.4f %8.4f   %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e  %13.6e %13.6e %13.6e   %13.6e \n"
                      ,x,y,z
                      ,Ex[i][j][k],  Ey[i][j][k],  Ez[i][j][k]
                      ,Bx[i][j][k],  By[i][j][k],  Bz[i][j][k]
                      ,Jxh[i][j][k], Jyh[i][j][k], Jzh[i][j][k]
                      ,Jxh[i][j][k]+Jx_ext[i][j][k], Jyh[i][j][k]+Jy_ext[i][j][k], Jzh[i][j][k]+Jz_ext[i][j][k]
                      ,rhon[i][j][k]
                    );
          }
    }
    fclose(fd);
  }
  else if (col->getWriteMethod() == "h5hut" || col->getWriteMethod() == "h5hutmix") {

    /* -------------------------------------------- */
    /* Parallel HDF5 output using the H5hut library */
    /* -------------------------------------------- */
    if (col->getFieldOutputCycle() != 0)
      if (cycle == first_cycle || isFieldOutput)
        WriteFieldsH5hut(ns, grid, EMf,  col, vct, cycle);

    if (col->getParticlesOutputCycle() != 0) 
      // if (cycle == first_cycle || cycle%(col->getParticlesOutputCycle())==0)
      if ((cycle == first_cycle && !(col->getSolInit()))
          || cycle%(col->getParticlesOutputCycle())==0)
        if (col->getWriteMethod() == "h5hutmix") {
          hdf5_agent.open_append(SaveDirName + "/proc" + num_proc.str() + ".hdf");
          output_mgr.output("position + velocity + q ", cycle, 1);
          hdf5_agent.close();
        }
        else if (col->getWriteMethod() == "h5hut")
          WritePartclH5hut(ns, grid, part, col, vct, cycle, false);

    if (col->getParticlesDownsampleOutputCycle() != 0) 
      // if ((cycle == first_cycle || cycle%(col->getParticlesDownsampleOutputCycle())==0) && (col->getParticlesDownsampleFactor() > 1))
      if (((cycle == first_cycle && !(col->getSolInit()))
          || cycle%(col->getParticlesDownsampleOutputCycle())==0) && (col->getParticlesDownsampleFactor() > 1))
        WriteDownsamplePartclH5hut(ns, grid, part, col, vct, cycle, false);

    if (TPns > 0)
      if (cycle % col->getTestParticlesOutputCycle() == 0)
        WritePartclH5hut(TPns, grid, testpart, col, vct, cycle, true);

    // VDF output (independent cycle from particles)
    if (col->getVDFOutputCycle() != 0)
      if (cycle == first_cycle || cycle % (col->getVDFOutputCycle()) == 0)
        WriteVDFH5hut(ns, part, col, vct, cycle);

  }
  else {

    // OUTPUT to large file, called proc**
    if (col->getFieldOutputCycle() != 0) {
      if (isFieldOutput) {
        hdf5_agent.open_append(SaveDirName + "/proc" + num_proc.str() + ".hdf");
        output_mgr.output("Eall + Ball + rhos + Jsall + pressure + Flux + NumPart + Qremoved", cycle);
        // Pressure tensor is available
        hdf5_agent.close();
      }
    }
    if (col->getParticlesOutputCycle() != 0) {
      if (cycle % (col->getParticlesOutputCycle()) == 0) {
        hdf5_agent.open_append(SaveDirName + "/proc" + num_proc.str() + ".hdf");
        output_mgr.output("position + velocity + q ", cycle, 1);
        hdf5_agent.close();
      }
    }
    if (TPns > 0 and  cycle % col->getTestParticlesOutputCycle() == 0) {
        hdf5_agent.open_append(SaveDirName + "/proc" + num_proc.str() + ".hdf");
        output_mgr.output("TestPart", cycle, 1);
        hdf5_agent.close();
    }
  }

  // TODO: For relativistic simulations, output particle distributions to txt files
  if (col->getRelativistic()) {
    if (col->getDistOutputCycle() != 0) {
      if (cycle == first_cycle || cycle%(col->getDistOutputCycle())==0) {

        double vmin, vmax;
        double *uDist,*du;
        double *fDist;
        uDist = new double[col->getDistNbins()];
        du = new double[col->getDistNbins()-1];
        fDist = new double[col->getDistNbins()-1];

        char place[128];
        const char* dirtxt = SaveDirName.c_str();
        FILE *fd;
        for (int is=0; is<ns; is++) {
          vmin = col->getDistMinVel()*fabs(col->getQOM(is));
          vmax = col->getDistMaxVel()*fabs(col->getQOM(is));
          // Output array of u at first cycle
          if (cycle==first_cycle && myrank==0) { 
            for (int iu=0; iu<col->getDistNbins(); iu++)  
              uDist[iu] = pow(10.0,double(iu)*1.0/(double(col->getDistNbins())-1.0)*(log10(vmax)-log10(vmin))+log10(vmin));
            for (int iu=0; iu<col->getDistNbins()-1; iu++)
              du[iu] = uDist[iu+1] - uDist[iu];
   
            sprintf(place,"%s/uDist_%d.txt",dirtxt,is);
            fd = fopen(place,"w");
            for (int iu=0; iu<col->getDistNbins(); iu++)
              fprintf(fd,"%13.6e \n", uDist[iu]);
            fclose(fd);
          } 
         
          fDist = part[is].getVelocityDistribution(col->getDistNbins(), vmin, vmax);

          // Output this species' distribution to txt
          if (myrank==0) {
            sprintf(place,"%s/fDist_%d_%06d.txt",dirtxt,is,cycle);
            fd = fopen(place,"w");
            for (int iu=0; iu<col->getDistNbins()-1; iu++)
              fprintf(fd,"%13.6e \n", fDist[iu]);
            fclose(fd);
          }
        }

      }
    }
  }

  // TODO: 3D VDFs at specific points like implemented in ipic

  // Go back to the Lagrangian frame 
  if (col->getLagrangian() == 1) {
    if (col->getFieldOutputCycle() != 0) {
      if (cycle == first_cycle || cycle%(col->getFieldOutputCycle())==0) {
        EMf->setLagrangianFrame(vct, grid, col, true);
        for (int i = 0; i < ns; i++) part[i].setLagrangianFrame(true);
      }
    }
  }
}


void c_Solver::Finalize() {

  // stop profiling
  clocks->stop(15);

  // deallocate
  delete[]Ke;
  delete[]momentum;
  delete[] Qremoved;
  // close MPI
  mpi->finalize_mpi();
}

