
#include "Collective.h"

/*! Read the input file from text file and put the data in a collective wrapper: if it's a restart read from input file basic sim data and load particles and EM field from restart file */
void Collective::ReadInput(string inputfile) {
  using namespace std;
  int test_verbose;
  // Loading the input file 
  ConfigFile config(inputfile);
  array_double arrayZero;
	arrayZero.a = 0.0;
	arrayZero.b = 0.0;
	arrayZero.c = 0.0;
	arrayZero.d = 0.0;
	arrayZero.e = 0.0;
	arrayZero.f = 0.0;

  // the following variables are ALWAYS taken from inputfile, even if restarting 
  try {
  {

#ifdef BATSRUS
    if(RESTART1)
    {
      cout<<" The fluid interface can not handle RESTART yet, aborting!\n"<<flush;
      abort();
    }
#endif
    itshift = 0;
    dt = config.read < double >("dt");
    ncycles = config.read < int >("ncycles");
    th = config.read < double >("th",1.0);
    config.readInto(Smooth, "Smooth",1.0); //1.0 means no smoothing
    config.readInto(Nvolte, "Nvolte",0);
    
    SmoothType  = config.read<string>("SmoothType", "default");
    SmoothCycle = config.read<int>("SmoothCycle", 1);


    SaveDirName = config.read < string > ("SaveDirName");
    RestartDirName = config.read < string > ("RestartDirName");
    ns = config.read < int >("ns");
    NpMaxNpRatio = config.read < double >("NpMaxNpRatio");
    // GEM Challenge 
    B0x = config.read <double>("B0x", 0.0);
    B0y = config.read <double>("B0y", 0.0);
    B0z = config.read <double>("B0z", 0.0);

    // Earth parameters
    B1x = config.read <double>("B1x", 0.0);
    B1y = config.read <double>("B1y", 0.0);
    B1z = config.read <double>("B1z", 0.0);

    //Electric Field
    E0x = config.read <double>("E0x", 0.0);
    E0y = config.read <double>("E0y", 0.0);
    E0z = config.read <double>("E0z", 0.0);

    // External Electric Field
    E0x_ext = config.read <double>("E0x_ext",0.0);
    E0y_ext = config.read <double>("E0y_ext",0.0);
    E0z_ext = config.read <double>("E0z_ext",0.0);
    // External MAgnetic Field
    B0x_ext = config.read <double>("B0x_ext",0.0);
    B0y_ext = config.read <double>("B0y_ext",0.0);
    B0z_ext = config.read <double>("B0z_ext",0.0);

    TimeScale = config.read <double>("TimeScale", 0.0);

    MemPartGb = config.read <double>("MemPartGb", -1);

    LambdaDamping = config.read<string>("LambdaDamping","no");
    LambdaRepopulator = config.read<string>("LambdaRepopulator","no");
    LambdaRemoval = config.read<string>("LambdaRemoval","no");
    LambdaField = config.read<string>("LambdaField","no");

    Gravity			  = config.read< bool >("Gravity",0);

    delta = config.read < double >("delta", 0);
    deltaBCtype = config.read < int >("deltaBCtype", 0);
    PW_rmin  = config.read < double >("PotentialWell_rmin", 0);
    PW_rmax  = config.read < double >("PotentialWell_rmax", 0);
    PW_depth = config.read < double >("PotentialWell_depth", 0);

    // Potential grids:
    NumPotGrids = config.read <int>("NumPotGrids",0);
    if (NumPotGrids > 0) {
      PotGridRadius = new double[NumPotGrids];
      PotGridProbDel = new double[NumPotGrids];
      PotGridPot = new double[NumPotGrids];
      array_double arrayGR = config.read<array_double>( "PotGridRadius");
      array_double arrayPD = config.read<array_double>( "PotGridProbDel");
      array_double arrayPC = config.read<array_double>( "PotGridPot");
      PotGridRadius[0] = arrayGR.a;
      PotGridProbDel[0]= arrayPD.a;
      PotGridPot[0]= arrayPC.a;
      if (NumPotGrids > 1) {
       PotGridRadius[1] = arrayGR.b;
       PotGridProbDel[1]= arrayPD.b;
      PotGridPot[1]= arrayPC.b;
      }
      if (NumPotGrids > 2){
       PotGridRadius[2] = arrayGR.c;
       PotGridProbDel[2]= arrayPD.c;
      PotGridPot[2]= arrayPC.c;
      }
      if (NumPotGrids > 3){
       PotGridRadius[3] = arrayGR.d;
       PotGridProbDel[3]= arrayPD.d;
      PotGridPot[3]= arrayPC.d;
      }
      if (NumPotGrids > 4){
       PotGridRadius[4] = arrayGR.e;
       PotGridProbDel[4]= arrayPD.e;
      PotGridPot[4]= arrayPC.e;
      }
      if (NumPotGrids > 5){
       PotGridRadius[5] = arrayGR.f;
       PotGridProbDel[5]= arrayPD.f;
       PotGridPot[5]= arrayPC.f;
      }
      PotGridPot[NumPotGrids-1] = 0;  // Last grid is grounded
    }



    Case              = config.read<string>("Case","GEM");
    FieldsInit        = config.read<string>("FieldsInit");
    PartInit          = config.read<string>("PartInit","FromFieldFile");
    PartInj           = config.read<string>("PartInj");
    wmethod           = config.read<string>("WriteMethod","h5hut");
    SimName           = config.read<string>("SimulationName","ECsim");
    PoissonCorrection = config.read<string>("PoissonCorrection","no");
    PoissonFreq       = config.read<int>("PoissonFreq", 1);
    PoissonMArho      = config.read<double>("PoissonMArho", 0.01);
    PoissonMAdiv      = config.read<double>("PoissonMAdiv", 1.0);
    PoissonMAres      = config.read<double>("PoissonMAres", 0.01);
    Cylindrical       = config.read < int >("Cylindrical",0);
    Lagrangian        = config.read < int >("Lagrangian", 0);
    zeroCurrent       = config.read < int >("ZeroCurrent", 0);
    probesFile        = config.read<string>("ProbesFile", "no");

    LangdonCorrection = config.read<double>("LangdonCorrection", 0);
    ChargeConserving = config.read<bool>("ChargeConserving", true);
    GaussCorrection   = config.read<string>("GaussCorrection", "no");
    GaussEpsilon      = config.read<double>("GaussEpsilon", 0.9);
    GaussGamma        = config.read<double>("GaussGamma", 0.51);
    GaussMaxShift     = config.read<double>("GaussMaxShift", 0.1);
    GaussDiagnostic   = config.read<int>("GaussDiagnostic", 0);
    SymmetricParticles = config.read<bool>("SymmetricParticles", true);
    RemoveDivE        = config.read<string>("RemoveDivE","no");
    CurlCurl        = config.read<bool>("CurlCurl",false);
    ExactMM        = config.read<bool>("ExactMM",true);
    AddExternalCurlB  = config.read<bool>("AddExternalCurlB",false);
    AddExternalCurlE  = config.read<bool>("AddExternalCurlE",false);
    EnergyConservingSmoothing  = config.read<bool>("EnergyConservingSmoothing",false);
    InnerObject       = config.read<string>("InnerObject","None");
    Relativistic      = config.read<bool>("Relativistic",false);
    RelativisticPusher = config.read<string>("RelativisticPusher","Boris");

    Scheme			  = config.read<string>("Scheme","default");
    if(!(CurlCurl)){
      int rank;
      MPI_Comm_rank(MPI_COMM_WORLD, &rank);
      if(Scheme == "default" || Scheme=="graddiv" || Scheme=="direct")
        if (rank == 0) cout << " Scheme 2nd order selected in the input file: "<< Scheme << endl;
      else {
        Scheme  = "default";
        if (rank == 0) cout << " Scheme 2nd order overridden: "<< Scheme << endl;
      }
    }

    ntimes = config.read < int >("ntimes",0);
    timeFile        = config.read<string>("TimeFile", "none");

    array_int array0;
        array0.a = array0.b = array0.c = array0.d = array0.e = array0.f = 0;
    array_double arrayd0;
                arrayd0.a = arrayd0.b = arrayd0.c = arrayd0.d = arrayd0.e = arrayd0.f = 2.0;

    //if (PartInit == "mix") {
           distr_spec = new int[ns];
           array_int distr_spec0 = config.read <array_int> ("DistSpec",array0);
           distr_spec[0] = distr_spec0.a;
           if (ns > 1)
             distr_spec[1] = distr_spec0.b;
           if (ns > 2)
             distr_spec[2] = distr_spec0.c;
           if (ns > 3)
             distr_spec[3] = distr_spec0.d;
           if (ns > 4)
             distr_spec[4] = distr_spec0.e;
           if (ns > 5)
             distr_spec[5] = distr_spec0.f;
 //       }

           k_kappa = new double[ns];
           array_double k_kappa0 = config.read <array_double> ("K_Kappa",arrayd0);
           k_kappa[0] = k_kappa0.a;
           if (ns > 1)
        	   k_kappa[1] = k_kappa0.b;
           if (ns > 2)
        	   k_kappa[2] = k_kappa0.c;
           if (ns > 3)
        	   k_kappa[3] = k_kappa0.d;
           if (ns > 4)
        	   k_kappa[4] = k_kappa0.e;
           if (ns > 5)
        	   k_kappa[5] = k_kappa0.f;

    rhoINIT = new double[ns];
    array_double rhoINIT0 = config.read < array_double > ("rhoINIT");
    rhoINIT[0] = rhoINIT0.a;
    if (ns > 1)
      rhoINIT[1] = rhoINIT0.b;
    if (ns > 2)
      rhoINIT[2] = rhoINIT0.c;
    if (ns > 3)
      rhoINIT[3] = rhoINIT0.d;
    if (ns > 4)
      rhoINIT[4] = rhoINIT0.e;
    if (ns > 5)
      rhoINIT[5] = rhoINIT0.f;

    rhoINJECT = new double[ns];
    array_double rhoINJECT0 = config.read<array_double>( "rhoINJECT" );
    rhoINJECT[0]=rhoINJECT0.a;
    if (ns > 1)
      rhoINJECT[1]=rhoINJECT0.b;
    if (ns > 2)
      rhoINJECT[2]=rhoINJECT0.c;
    if (ns > 3)
      rhoINJECT[3]=rhoINJECT0.d;
    if (ns > 4)
      rhoINJECT[4]=rhoINJECT0.e;
    if (ns > 5)
      rhoINJECT[5]=rhoINJECT0.f;

    // take the tolerance of the solvers
    GMREStol = config.read < double >("GMREStol",1e-6);
    POISStol = config.read < double >("POISStol", 0);
    if (POISStol == 0) POISStol = GMREStol;
    NiterMover = config.read < int >("NiterMover",3);
    NiterGMRES = config.read < int >("NiterGMRES",100);
    CFL_Particle = config.read < bool >("CFL_Particle",true);

    // take the injection of the particless
    double Vinj0 = config.read < double >("Vinj", 0);
    array_double arrayVinj0;
    arrayVinj0.a = arrayVinj0.b = arrayVinj0.c = arrayVinj0.d = arrayVinj0.e = arrayVinj0.f = Vinj0;
    Vinj  = new double[ns];
    array_double arrayVinj = config.read<array_double>( "Vinj", arrayVinj0);
    Vinj[0]=arrayVinj.a;
    if (ns > 1)
      Vinj[1]=arrayVinj.b;
    if (ns > 2)
      Vinj[2]=arrayVinj.c;
    if (ns > 3)
      Vinj[3]=arrayVinj.d;
    if (ns > 4)
      Vinj[4]=arrayVinj.e;
    if (ns > 5)
      Vinj[5]=arrayVinj.f;

    SaveHeatFluxTensor = config.read < bool > ("SaveHeatFluxTensor", false);
    // take the output cycles
    FieldOutputCycle = config.read < int >("FieldOutputCycle");
    BurstOutput = config.read < int >("BurstOutput", 0);
    ParticlesOutputCycle = config.read < int >("ParticlesOutputCycle");
    ParticlesDownsampleOutputCycle = config.read < int >("ParticlesDownsampleOutputCycle",ParticlesOutputCycle);
    ParticlesDownsampleFactor = config.read < int >("ParticlesDownsampleFactor",1);
    DistOutputCycle = config.read < int >("DistOutputCycle",0);
    DistNbins = config.read < int >("DistNbins",90);
    DistMinVel = config.read < double >("DistMinVel",1e-6);
    DistMaxVel = config.read < double >("DistMaxVel",1e3);
    VDFOutputCycle = config.read < int >("VDFOutputCycle",0);

    RestartOutputCycle = config.read < int >("RestartOutputCycle");
    DiagnosticsOutputCycle = config.read < int >("DiagnosticsOutputCycle", FieldOutputCycle);
    VirtualProbesOutputCycle = config.read < int >("VirtualProbesOutputCycle", VirtualProbesOutputCycle);
  }

  SolInit = false;
  if (RESTART1) {               // you are restarting
    cout << " WARNING: Performing a restart with the classic files. " << endl;

    RestartDirName = config.read < string > ("RestartDirName");
    ReadRestart(RestartDirName);
  }
  else if (SOLINIT1) {
#ifdef USEH5HUT
    SolInit  = true;
    initfile = FieldsInit;

    /* ------------------------------------ */
    /* Verify that the file name is correct */
    /* ------------------------------------ */
    stringstream ss;
    string       ff;
    unsigned first = initfile.find_last_of("-") + 1;
    unsigned last  = initfile.find_last_of("_");
    ss << initfile.substr(first, last-first);
    ss >> ff;

    if (ff=="Fields"){

      /* ---------------------------------- */
      /* Get the cycle number from the name */
      /* ---------------------------------- */
      first = initfile.find_last_of("_") + 1;
      last  = initfile.find_last_of(".h5");
      ss.clear();
      ss.str(string());
      ss << initfile.substr(first, last-first);
      ss >> last_cycle;

      /* --------------------------------- */
      /* Extract the base name of the file */
      /* --------------------------------- */
      last  = initfile.find_last_of("-");
      ss.clear();
      ss.str(string());
      ss << initfile.substr(0, last);
      ss >> ff;

      initfile = ff;

    }
    else {
      cout << " ERROR: The name of the initial file is incorrect, please verify that you are " << endl;
      cout << "        using an Ecsim file with the correct name: FileName-Fields_000000.h5" << endl;
    }

#else
    cout << " ERROR: You want to restart from an HDF5 initial solution using the H5hut library. " << endl;
    cout << "        However, the code was compiled without the H5hut options." << endl;
    abort();
#endif
  }

  if(!RESTART1) {

    if (!SOLINIT1) last_cycle = -1;
    restart_status = 0;
    c = config.read < double >("c");

#ifdef BATSRUS
    // set grid size and resolution based on the initial file from fluid code
    Lx =  getFluidLx();
    Ly =  getFluidLy();
    Lz =  getFluidLz();
    nxc = getFluidNxc();
    nyc = getFluidNyc();
    nzc = getFluidNzc();
#else
    Lx = config.read < double >("Lx");
    Ly = config.read < double >("Ly");
    Lz = config.read < double >("Lz");
    nxc = config.read < int >("nxc");
    nyc = config.read < int >("nyc");
    nzc = config.read < int >("nzc");

    if (nzc == 1) {
      if (nyc == 1) {
        ndim = 1;
      } else if (nxc > 1) {
        ndim = 2;
      } else {
        fprintf(stderr,"ERROR: 1D case has to be done in the x direction\n\n");
        MPI_Abort(MPI_COMM_WORLD, -1);
      }
    } else {
      if ((nyc > 1) && (nxc > 1)) {
        ndim = 3;
      } else {
        fprintf(stderr,"ERROR: 1D case has to be done in the x direction. For 2D ncz has to be 1\n\n");
        MPI_Abort(MPI_COMM_WORLD, -1);
      }
      
    }
#endif

    x_center = config.read < double >("x_center", 0.0);
    y_center = config.read < double >("y_center", 0.0);
    z_center = config.read < double >("z_center", 0.0);
    L_square = config.read < double >("L_square", 0.0);

    coilD = config.read<double>( "CoilD", 0.0);
    coilSpacing = config.read<double>( "CoilSpacing", 0.0);
    coilThickness = config.read<double>( "CoilThickness", 0.0);

    sameKineticEnergy = config.read<string>("SameKineticEnergy", "no");

    npcelx = new int[ns];
    npcely = new int[ns];
    npcelz = new int[ns];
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

    npcelx_inj = new int[ns];
    npcely_inj = new int[ns];
    npcelz_inj = new int[ns];
    x_center_inj = new double[ns];
    y_center_inj = new double[ns];
    z_center_inj = new double[ns];
    L_square_inj = new double[ns];
    uth_inj = new double[ns];
    vth_inj = new double[ns];
    wth_inj = new double[ns];
    u0_inj = new double[ns];
    v0_inj = new double[ns];
    w0_inj = new double[ns];
    NP_inj = new int[ns];
    QP_inj = new double[ns];

    times_at_time = new double[10];

    array_int npcelx0 = config.read < array_int > ("npcelx");
    array_int npcely0 = config.read < array_int > ("npcely");
    array_int npcelz0 = config.read < array_int > ("npcelz");
    array_double qom0 = config.read < array_double > ("qom");
    array_double uth0 = config.read < array_double > ("uth");
    array_double vth0 = config.read < array_double > ("vth");
    array_double wth0 = config.read < array_double > ("wth");
    array_double u00 = config.read < array_double > ("u0");
    array_double v00 = config.read < array_double > ("v0");
    array_double w00 = config.read < array_double > ("w0");

    array_double u10 = config.read < array_double > ("u1",u00);
    array_double v10 = config.read < array_double > ("v1",v00);
    array_double w10 = config.read < array_double > ("w1",w00);
    array_double uth10 = config.read < array_double > ("uth1",uth0);
    array_double vth10 = config.read < array_double > ("vth1",vth0);
    array_double wth10 = config.read < array_double > ("wth1",wth0);

    array_double uth_inj0 = config.read < array_double > ("uth_inj",uth0);
    array_double vth_inj0 = config.read < array_double > ("vth_inj",vth0);
    array_double wth_inj0 = config.read < array_double > ("wth_inj",wth0);
    array_double u0_inj0 = config.read < array_double > ("u0_inj", u00);
    array_double v0_inj0 = config.read < array_double > ("v0_inj", v00);
    array_double w0_inj0 = config.read < array_double > ("w0_inj", w00);

    CycleStopInject = config.read < int >("CycleStopInject",10);

    array_double arrayInjX, arrayInjY, arrayInjZ, arrayInjL;
		arrayInjX.a = arrayInjX.b = arrayInjX.c = arrayInjX.e = arrayInjX.d = arrayInjX.f = x_center;
		arrayInjY.a = arrayInjY.b = arrayInjY.c = arrayInjY.e = arrayInjY.d = arrayInjY.f = y_center;
		arrayInjZ.a = arrayInjZ.b = arrayInjZ.c = arrayInjZ.e = arrayInjZ.d = arrayInjZ.f = z_center;
		arrayInjL.a = arrayInjL.b = arrayInjL.c = arrayInjL.e = arrayInjL.d = arrayInjL.f = L_square;
    array_double xceninj = config.read < array_double > ("x_center_inj", arrayInjX);
    array_double yceninj = config.read < array_double > ("y_center_inj", arrayInjY);
    array_double zceninj = config.read < array_double > ("z_center_inj", arrayInjZ);
    array_double lsquinj = config.read < array_double > ("L_square_inj", arrayInjL);

    array_int npcelx0_inj = config.read < array_int > ("npcelx_inj", npcelx0);
    array_int npcely0_inj = config.read < array_int > ("npcely_inj", npcely0);
    array_int npcelz0_inj = config.read < array_int > ("npcelz_inj", npcelz0);

    array_int arrayNPinj0;
		arrayNPinj0.a = arrayNPinj0.b = arrayNPinj0.c = arrayNPinj0.e = arrayNPinj0.d = arrayNPinj0.f = -1;
    array_int arrayNPinj = config.read<array_int>("NP_inj",arrayNPinj0);
    array_double arrayQPinj0;
		arrayQPinj0.a = arrayQPinj0.b = arrayQPinj0.c = arrayQPinj0.e = arrayQPinj0.d = arrayQPinj0.f = 0;
    array_double arrayQPinj = config.read<array_double>("QP_inj",arrayQPinj0);

    npcelx[0] = npcelx0.a;
    npcely[0] = npcely0.a;
    npcelz[0] = npcelz0.a;
    npcelx_inj[0] = npcelx0_inj.a;
    npcely_inj[0] = npcely0_inj.a;
    npcelz_inj[0] = npcelz0_inj.a;
    qom[0] = qom0.a;
    uth[0] = uth0.a;
    vth[0] = vth0.a;
    wth[0] = wth0.a;
    u0[0] = u00.a;
    v0[0] = v00.a;
    w0[0] = w00.a;
    u1[0] = u10.a;
    v1[0] = v10.a;
    w1[0] = w10.a;
    uth1[0] = uth10.a;
    vth1[0] = vth10.a;
    wth1[0] = wth10.a;
    uth_inj[0] = uth_inj0.a;
    vth_inj[0] = vth_inj0.a;
    wth_inj[0] = wth_inj0.a;
    u0_inj[0] = u0_inj0.a;
    v0_inj[0] = v0_inj0.a;
    w0_inj[0] = w0_inj0.a;
    x_center_inj[0] = xceninj.a;
    y_center_inj[0] = yceninj.a;
    z_center_inj[0] = zceninj.a;
    L_square_inj[0] = lsquinj.a;
    NP_inj[0] = arrayNPinj.a;
    QP_inj[0] = arrayQPinj.a;

    if (ns > 1) {
      npcelx[1] = npcelx0.b;
      npcely[1] = npcely0.b;
      npcelz[1] = npcelz0.b;
      npcelx_inj[1] = npcelx0_inj.b;
      npcely_inj[1] = npcely0_inj.b;
      npcelz_inj[1] = npcelz0_inj.b;
      qom[1] = qom0.b;
      uth[1] = uth0.b;
      vth[1] = vth0.b;
      wth[1] = wth0.b;
      u0[1] = u00.b;
      v0[1] = v00.b;
      w0[1] = w00.b;
      u1[1] = u10.b;
      v1[1] = v10.b;
      w1[1] = w10.b;
      uth1[1] = uth10.b;
      vth1[1] = vth10.b;
      wth1[1] = wth10.b;
      uth_inj[1] = uth_inj0.b;
      vth_inj[1] = vth_inj0.b;
      wth_inj[1] = wth_inj0.b;
      u0_inj[1] = u0_inj0.b;
      v0_inj[1] = v0_inj0.b;
      w0_inj[1] = w0_inj0.b;
      NP_inj[1] = arrayNPinj.b;
      QP_inj[1] = arrayQPinj.b;
      x_center_inj[1] = xceninj.b;
      y_center_inj[1] = yceninj.b;
      z_center_inj[1] = zceninj.b;
      L_square_inj[1] = lsquinj.b;
    }
    if (ns > 2) {
      npcelx[2] = npcelx0.c;
      npcely[2] = npcely0.c;
      npcelz[2] = npcelz0.c;
      npcelx_inj[2] = npcelx0_inj.c;
      npcely_inj[2] = npcely0_inj.c;
      npcelz_inj[2] = npcelz0_inj.c;
      qom[2] = qom0.c;
      uth[2] = uth0.c;
      vth[2] = vth0.c;
      wth[2] = wth0.c;
      u0[2] = u00.c;
      v0[2] = v00.c;
      w0[2] = w00.c;
      u1[2] = u10.c;
      v1[2] = v10.c;
      w1[2] = w10.c;
      uth1[2] = uth10.c;
      vth1[2] = vth10.c;
      wth1[2] = wth10.c;
      uth_inj[2] = uth_inj0.c;
      vth_inj[2] = vth_inj0.c;
      wth_inj[2] = wth_inj0.c;
      u0_inj[2] = u0_inj0.c;
      v0_inj[2] = v0_inj0.c;
      w0_inj[2] = w0_inj0.c;
      NP_inj[2] = arrayNPinj.c;
      QP_inj[2] = arrayQPinj.c;
      x_center_inj[2] = xceninj.c;
      y_center_inj[2] = yceninj.c;
      z_center_inj[2] = zceninj.c;
      L_square_inj[2] = lsquinj.c;
    }
    if (ns > 3) {
      npcelx[3] = npcelx0.d;
      npcely[3] = npcely0.d;
      npcelz[3] = npcelz0.d;
      npcelx_inj[3] = npcelx0_inj.d;
      npcely_inj[3] = npcely0_inj.d;
      npcelz_inj[3] = npcelz0_inj.d;
      qom[3] = qom0.d;
      uth[3] = uth0.d;
      vth[3] = vth0.d;
      wth[3] = wth0.d;
      u0[3] = u00.d;
      v0[3] = v00.d;
      w0[3] = w00.d;
      u1[3] = u10.d;
      v1[3] = v10.d;
      w1[3] = w10.d;
      uth1[3] = uth10.d;
      vth1[3] = vth10.d;
      wth1[3] = wth10.d;
      uth_inj[3] = uth_inj0.d;
      vth_inj[3] = vth_inj0.d;
      wth_inj[3] = wth_inj0.d;
      u0_inj[3] = u0_inj0.d;
      v0_inj[3] = v0_inj0.d;
      w0_inj[3] = w0_inj0.d;
      NP_inj[3] = arrayNPinj.d;
      QP_inj[3] = arrayQPinj.d;
      x_center_inj[3] = xceninj.d;
      y_center_inj[3] = yceninj.d;
      z_center_inj[3] = zceninj.d;
      L_square_inj[3] = lsquinj.d;
    }
    if (ns > 4) {
      npcelx[4] = npcelx0.e;
      npcely[4] = npcely0.e;
      npcelz[4] = npcelz0.e;
      npcelx_inj[4] = npcelx0_inj.e;
      npcely_inj[4] = npcely0_inj.e;
      npcelz_inj[4] = npcelz0_inj.e;
      qom[4] = qom0.e;
      uth[4] = uth0.e;
      vth[4] = vth0.e;
      wth[4] = wth0.e;
      u0[4] = u00.e;
      v0[4] = v00.e;
      w0[4] = w00.e;
      u1[4] = u10.e;
      v1[4] = v10.e;
      w1[4] = w10.e;
      uth1[4] = uth10.e;
      vth1[4] = vth10.e;
      wth1[4] = wth10.e;
      uth_inj[4] = uth_inj0.e;
      vth_inj[4] = vth_inj0.e;
      wth_inj[4] = wth_inj0.e;
      u0_inj[4] = u0_inj0.e;
      v0_inj[4] = v0_inj0.e;
      w0_inj[4] = w0_inj0.e;
      NP_inj[4] = arrayNPinj.e;
      QP_inj[4] = arrayQPinj.e;
      x_center_inj[4] = xceninj.e;
      y_center_inj[4] = yceninj.e;
      z_center_inj[4] = zceninj.e;
      L_square_inj[4] = lsquinj.e;
    }
    if (ns > 5) {
      npcelx[5] = npcelx0.f;
      npcely[5] = npcely0.f;
      npcelz[5] = npcelz0.f;
      npcelx_inj[5] = npcelx0_inj.f;
      npcely_inj[5] = npcely0_inj.f;
      npcelz_inj[5] = npcelz0_inj.f;
      qom[5] = qom0.f;
      uth[5] = uth0.f;
      vth[5] = vth0.f;
      wth[5] = wth0.f;
      u0[5] = u00.f;
      v0[5] = v00.f;
      w0[5] = w00.f;
      u1[5] = u10.f;
      v1[5] = v10.f;
      w1[5] = w10.f;
      uth1[5] = uth10.f;
      vth1[5] = vth10.f;
      wth1[5] = wth10.f;
      uth_inj[5] = uth_inj0.f;
      vth_inj[5] = vth_inj0.f;
      wth_inj[5] = wth_inj0.f;
      u0_inj[5] = u0_inj0.f;
      v0_inj[5] = v0_inj0.f;
      w0_inj[5] = w0_inj0.f;
      NP_inj[5] = arrayNPinj.f;
      QP_inj[5] = arrayQPinj.f;
      x_center_inj[5] = xceninj.f;
      y_center_inj[5] = yceninj.f;
      z_center_inj[5] = zceninj.f;
      L_square_inj[5] = lsquinj.f;
    }

    Fac_maxNP = config.read<double>("Fac_maxNP", 1.0);
    Fac_injNP = config.read<double>("Fac_injNP", 1.0);

    secondInjector = config.read<string>("secondInjector", "no");
    if (secondInjector == "yes") {
      x_center_inj2 = new double[ns];
      y_center_inj2 = new double[ns];
      z_center_inj2 = new double[ns];
      L_square_inj2 = new double[ns];
      u0_inj2 = new double[ns];
      v0_inj2 = new double[ns];
      w0_inj2 = new double[ns];
      
      array_double u0_inj0_2 = config.read < array_double > ("u0_inj2");
      array_double v0_inj0_2 = config.read < array_double > ("v0_inj2");
      array_double w0_inj0_2 = config.read < array_double > ("w0_inj2");
      array_double xceninj_2 = config.read < array_double > ("x_center_inj2");
      array_double yceninj_2 = config.read < array_double > ("y_center_inj2");
      array_double zceninj_2 = config.read < array_double > ("z_center_inj2");
      array_double lsquinj_2 = config.read < array_double > ("L_square_inj2");
      u0_inj2[0] = u0_inj0_2.a;
      v0_inj2[0] = v0_inj0_2.a;
      w0_inj2[0] = w0_inj0_2.a;
      x_center_inj2[0] = xceninj_2.a;
      y_center_inj2[0] = yceninj_2.a;
      z_center_inj2[0] = zceninj_2.a;
      L_square_inj2[0] = lsquinj_2.a;
      if (ns > 1) {
        u0_inj2[1] = u0_inj0_2.b;
        v0_inj2[1] = v0_inj0_2.b;
        w0_inj2[1] = w0_inj0_2.b;
        x_center_inj2[1] = xceninj_2.b;
        y_center_inj2[1] = yceninj_2.b;
        z_center_inj2[1] = zceninj_2.b;
        L_square_inj2[1] = lsquinj_2.b;
      }
      if (ns > 2) {
        u0_inj2[2] = u0_inj0_2.c;
        v0_inj2[2] = v0_inj0_2.c;
        w0_inj2[2] = w0_inj0_2.c;
        x_center_inj2[2] = xceninj_2.c;
        y_center_inj2[2] = yceninj_2.c;
        z_center_inj2[2] = zceninj_2.c;
        L_square_inj2[2] = lsquinj_2.c;
      }
      if (ns > 3) {
        u0_inj2[3] = u0_inj0_2.d;
        v0_inj2[3] = v0_inj0_2.d;
        w0_inj2[3] = w0_inj0_2.d;
        x_center_inj2[3] = xceninj_2.d;
        y_center_inj2[3] = yceninj_2.d;
        z_center_inj2[3] = zceninj_2.d;
        L_square_inj2[3] = lsquinj_2.d;
      }
      if (ns > 4) {
        u0_inj2[4] = u0_inj0_2.e;
        v0_inj2[4] = v0_inj0_2.e;
        w0_inj2[4] = w0_inj0_2.e;
        x_center_inj2[4] = xceninj_2.e;
        y_center_inj2[4] = yceninj_2.e;
        z_center_inj2[4] = zceninj_2.e;
        L_square_inj2[4] = lsquinj_2.e;
      }
      if (ns > 5) {
        u0_inj2[5] = u0_inj0_2.f;
        v0_inj2[5] = v0_inj0_2.f;
        w0_inj2[5] = w0_inj0_2.f;
        x_center_inj2[5] = xceninj_2.f;
        y_center_inj2[5] = yceninj_2.f;
        z_center_inj2[5] = zceninj_2.f;
        L_square_inj2[5] = lsquinj_2.f;
      }
    }

    // Test particles
    TP_ns = config.read < int >("TP_ns", 0);
    if (TP_ns > 0) {
      TestParticlesOutputCycle = config.read < int >("TestParticlesOutputCycle", 0);
      TP_rhoINIT = new double[TP_ns];
      array_double TP_rhoINIT0 = config.read < array_double > ("TP_rhoINIT");
      TP_rhoINIT[0] = TP_rhoINIT0.a;
      if (TP_ns > 1)
        TP_rhoINIT[1] = TP_rhoINIT0.b;
      if (TP_ns > 2)
        TP_rhoINIT[2] = TP_rhoINIT0.c;
      if (TP_ns > 3)
        TP_rhoINIT[3] = TP_rhoINIT0.d;
      if (TP_ns > 4)
        TP_rhoINIT[4] = TP_rhoINIT0.e;
      if (TP_ns > 5)
        TP_rhoINIT[5] = TP_rhoINIT0.f;

      TP_npcelx = new int[TP_ns];
      TP_npcely = new int[TP_ns];
      TP_npcelz = new int[TP_ns];
      TP_qom = new double[TP_ns];
      TP_uth = new double[TP_ns];
      TP_vth = new double[TP_ns];
      TP_wth = new double[TP_ns];
      TP_u0 = new double[TP_ns];
      TP_v0 = new double[TP_ns];
      TP_w0 = new double[TP_ns];
      TP_x_center = new double[TP_ns];
      TP_y_center = new double[TP_ns];
      TP_z_center = new double[TP_ns];
      TP_L_square = new double[TP_ns];
  
      array_int TP_npcelx0 = config.read < array_int > ("TP_npcelx");
      array_int TP_npcely0 = config.read < array_int > ("TP_npcely");
      array_int TP_npcelz0 = config.read < array_int > ("TP_npcelz");
      array_double TP_qom0 = config.read < array_double > ("TP_qom");
      array_double TP_uth0 = config.read < array_double > ("TP_uth");
      array_double TP_vth0 = config.read < array_double > ("TP_vth");
      array_double TP_wth0 = config.read < array_double > ("TP_wth");
      array_double TP_u00 = config.read < array_double > ("TP_u0");
      array_double TP_v00 = config.read < array_double > ("TP_v0");
      array_double TP_w00 = config.read < array_double > ("TP_w0");
  
      array_double TP_arrayX, TP_arrayY, TP_arrayZ, TP_arrayL;
  		TP_arrayX.a = TP_arrayX.b = TP_arrayX.c = TP_arrayX.e = TP_arrayX.d = TP_arrayX.f = x_center;
  		TP_arrayY.a = TP_arrayY.b = TP_arrayY.c = TP_arrayY.e = TP_arrayY.d = TP_arrayY.f = y_center;
  		TP_arrayZ.a = TP_arrayZ.b = TP_arrayZ.c = TP_arrayZ.e = TP_arrayZ.d = TP_arrayZ.f = z_center;
  		TP_arrayL.a = TP_arrayL.b = TP_arrayL.c = TP_arrayL.e = TP_arrayL.d = TP_arrayL.f = L_square;
      array_double TP_xcen = config.read < array_double > ("TP_x_center", TP_arrayX);
      array_double TP_ycen = config.read < array_double > ("TP_y_center", TP_arrayY);
      array_double TP_zcen = config.read < array_double > ("TP_z_center", TP_arrayZ);
      array_double TP_lsqu = config.read < array_double > ("TP_L_square", TP_arrayL);
  
      TP_npcelx[0] = TP_npcelx0.a;
      TP_npcely[0] = TP_npcely0.a;
      TP_npcelz[0] = TP_npcelz0.a;
      TP_qom[0] = TP_qom0.a;
      TP_uth[0] = TP_uth0.a;
      TP_vth[0] = TP_vth0.a;
      TP_wth[0] = TP_wth0.a;
      TP_u0[0] = TP_u00.a;
      TP_v0[0] = TP_v00.a;
      TP_w0[0] = TP_w00.a;
      TP_x_center[0] = TP_xcen.a;
      TP_y_center[0] = TP_ycen.a;
      TP_z_center[0] = TP_zcen.a;
      TP_L_square[0] = TP_lsqu.a;
  
      if (TP_ns > 1) {
        TP_npcelx[1] = TP_npcelx0.b;
        TP_npcely[1] = TP_npcely0.b;
        TP_npcelz[1] = TP_npcelz0.b;
        TP_qom[1] = TP_qom0.b;
        TP_uth[1] = TP_uth0.b;
        TP_vth[1] = TP_vth0.b;
        TP_wth[1] = TP_wth0.b;
        TP_u0[1] = TP_u00.b;
        TP_v0[1] = TP_v00.b;
        TP_w0[1] = TP_w00.b;
        TP_x_center[1] = TP_xcen.b;
        TP_y_center[1] = TP_ycen.b;
        TP_z_center[1] = TP_zcen.b;
        TP_L_square[1] = TP_lsqu.b;
      }
      if (TP_ns > 2) {
        TP_npcelx[2] = TP_npcelx0.c;
        TP_npcely[2] = TP_npcely0.c;
        TP_npcelz[2] = TP_npcelz0.c;
        TP_qom[2] = TP_qom0.c;
        TP_uth[2] = TP_uth0.c;
        TP_vth[2] = TP_vth0.c;
        TP_wth[2] = TP_wth0.c;
        TP_u0[2] = TP_u00.c;
        TP_v0[2] = TP_v00.c;
        TP_w0[2] = TP_w00.c;
        TP_x_center[2] = TP_xcen.c;
        TP_y_center[2] = TP_ycen.c;
        TP_z_center[2] = TP_zcen.c;
        TP_L_square[2] = TP_lsqu.c;
      }
      if (TP_ns > 3) {
        TP_npcelx[3] = TP_npcelx0.d;
        TP_npcely[3] = TP_npcely0.d;
        TP_npcelz[3] = TP_npcelz0.d;
        TP_qom[3] = TP_qom0.d;
        TP_uth[3] = TP_uth0.d;
        TP_vth[3] = TP_vth0.d;
        TP_wth[3] = TP_wth0.d;
        TP_u0[3] = TP_u00.d;
        TP_v0[3] = TP_v00.d;
        TP_w0[3] = TP_w00.d;
        TP_x_center[3] = TP_xcen.d;
        TP_y_center[3] = TP_ycen.d;
        TP_z_center[3] = TP_zcen.d;
        TP_L_square[3] = TP_lsqu.d;
      }
      if (TP_ns > 4) {
        TP_npcelx[4] = TP_npcelx0.e;
        TP_npcely[4] = TP_npcely0.e;
        TP_npcelz[4] = TP_npcelz0.e;
        TP_qom[4] = TP_qom0.e;
        TP_uth[4] = TP_uth0.e;
        TP_vth[4] = TP_vth0.e;
        TP_wth[4] = TP_wth0.e;
        TP_u0[4] = TP_u00.e;
        TP_v0[4] = TP_v00.e;
        TP_w0[4] = TP_w00.e;
        TP_x_center[4] = TP_xcen.e;
        TP_y_center[4] = TP_ycen.e;
        TP_z_center[4] = TP_zcen.e;
        TP_L_square[4] = TP_lsqu.e;
      }
      if (TP_ns > 5) {
        TP_npcelx[5] = TP_npcelx0.f;
        TP_npcely[5] = TP_npcely0.f;
        TP_npcelz[5] = TP_npcelz0.f;
        TP_qom[5] = TP_qom0.f;
        TP_uth[5] = TP_uth0.f;
        TP_vth[5] = TP_vth0.f;
        TP_wth[5] = TP_wth0.f;
        TP_u0[5] = TP_u00.f;
        TP_v0[5] = TP_v00.f;
        TP_w0[5] = TP_w00.f;
        TP_x_center[5] = TP_xcen.f;
        TP_y_center[5] = TP_ycen.f;
        TP_z_center[5] = TP_zcen.f;
        TP_L_square[5] = TP_lsqu.f;
      }
    }

    testIDfile = config.read<string>("TestIDfile", "no");

    u_bulk = u0[0];
    v_bulk = v0[0];
    w_bulk = w0[0];

    verbose = config.read < bool > ("verbose");

    // Custom problem parameters (up to 6)
    nparam = config.read <int> ("nparam",0);
    if (nparam>0) {
      input_param = new double[nparam];
      array_double input_param0 = config.read < array_double > ("parameters");
      input_param[0] = input_param0.a;
      if (nparam>1) input_param[1] = input_param0.b;
      if (nparam>2) input_param[2] = input_param0.c;
      if (nparam>3) input_param[3] = input_param0.d;
      if (nparam>4) input_param[4] = input_param0.e;
      if (nparam>5) input_param[5] = input_param0.f;
    }

    // MPI topology and periodicity
    XLEN      = config.read < int > ("XLEN",1);
    YLEN      = config.read < int > ("YLEN",1);
    ZLEN      = config.read < int > ("ZLEN",1);
    PERIODICX = config.read < bool >("PERIODICX");
    PERIODICY = config.read < bool >("PERIODICY");
    PERIODICZ = config.read < bool >("PERIODICZ");

    // In cylindrical coordinates the x direction cannot be periodic
    if (Cylindrical == 1) {
        int rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        if (rank == 0) {
          fprintf(stdout,"WARNING: in cylindrical coordinates the following setup is required:"
                         "\t PERIODICX = 0\n"
                         "\t PERIODICZ = 1\n"
                         "\t npcelz    = 1\n"
                         "The values in the input file are ignored\n");
        }
        PERIODICX = false;
        PERIODICZ = true;
        nzc = 1;
    }


    // PHI Electrostatic Potential 
    bcPHIfaceXright = config.read < int >("bcPHIfaceXright");
    bcPHIfaceXleft  = config.read < int >("bcPHIfaceXleft");
    bcPHIfaceYright = config.read < int >("bcPHIfaceYright");
    bcPHIfaceYleft  = config.read < int >("bcPHIfaceYleft");
    bcPHIfaceZright = config.read < int >("bcPHIfaceZright");
    bcPHIfaceZleft  = config.read < int >("bcPHIfaceZleft");

    // EM field boundary condition
    bcEMfaceXright = config.read < int >("bcEMfaceXright");
    bcEMfaceXleft  = config.read < int >("bcEMfaceXleft");
    bcEMfaceYright = config.read < int >("bcEMfaceYright");
    bcEMfaceYleft  = config.read < int >("bcEMfaceYleft");
    bcEMfaceZright = config.read < int >("bcEMfaceZright");
    bcEMfaceZleft  = config.read < int >("bcEMfaceZleft");

    /*  ---------------------------------------------------------- */
    /*  Electric and Magnetic field boundary conditions for BCface */
    /*  ---------------------------------------------------------- */
    // if bcEM* is 0: perfect conductor, if bcEM* is not 0: perfect mirror
    // perfect conductor: normal = free, perpendicular = 0   
    // perfect mirror   : normal = 0,    perpendicular = free
    /*  ---------------------------------------------------------- */

    /* X component in faces Xright, Xleft, Yright, Yleft, Zright and Zleft (0, 1, 2, 3, 4, 5) */
    bcEx[0] = bcEMfaceXright == 0 ? 2 : 2;   bcBx[0] = bcEMfaceXright == 0 ? 1 : 2;
    bcEx[1] = bcEMfaceXleft  == 0 ? 2 : 2;   bcBx[1] = bcEMfaceXleft  == 0 ? 1 : 2;
    bcEx[2] = bcEMfaceYright == 0 ? 1 : 2;   bcBx[2] = bcEMfaceYright == 0 ? 1 : 2;
    bcEx[3] = bcEMfaceYleft  == 0 ? 1 : 2;   bcBx[3] = bcEMfaceYleft  == 0 ? 1 : 2;
    bcEx[4] = bcEMfaceZright == 0 ? 1 : 2;   bcBx[4] = bcEMfaceZright == 0 ? 1 : 2;
    bcEx[5] = bcEMfaceZleft  == 0 ? 1 : 2;   bcBx[5] = bcEMfaceZleft  == 0 ? 1 : 2;
    /* Y component */
    bcEy[0] = bcEMfaceXright == 0 ? 1 : 2;   bcBy[0] = bcEMfaceXright == 0 ? 2 : 2;
    bcEy[1] = bcEMfaceXleft  == 0 ? 1 : 2;   bcBy[1] = bcEMfaceXleft  == 0 ? 2 : 2;
    bcEy[2] = bcEMfaceYright == 0 ? 2 : 2;   bcBy[2] = bcEMfaceYright == 0 ? 1 : 2;
    bcEy[3] = bcEMfaceYleft  == 0 ? 2 : 2;   bcBy[3] = bcEMfaceYleft  == 0 ? 1 : 2;
    bcEy[4] = bcEMfaceZright == 0 ? 1 : 2;   bcBy[4] = bcEMfaceZright == 0 ? 2 : 2;
    bcEy[5] = bcEMfaceZleft  == 0 ? 1 : 2;   bcBy[5] = bcEMfaceZleft  == 0 ? 2 : 2;
    /* Z component */
    bcEz[0] = bcEMfaceXright == 0 ? 1 : 2;   bcBz[0] = bcEMfaceXright == 0 ? 2 : 2;
    bcEz[1] = bcEMfaceXleft  == 0 ? 1 : 2;   bcBz[1] = bcEMfaceXleft  == 0 ? 2 : 2;
    bcEz[2] = bcEMfaceYright == 0 ? 1 : 2;   bcBz[2] = bcEMfaceYright == 0 ? 2 : 2;
    bcEz[3] = bcEMfaceYleft  == 0 ? 1 : 2;   bcBz[3] = bcEMfaceYleft  == 0 ? 2 : 2;
    bcEz[4] = bcEMfaceZright == 0 ? 2 : 2;   bcBz[4] = bcEMfaceZright == 0 ? 1 : 2;
    bcEz[5] = bcEMfaceZleft  == 0 ? 2 : 2;   bcBz[5] = bcEMfaceZleft  == 0 ? 1 : 2;

    // Particles Boundary condition
    bcPfaceXright = config.read < int >("bcPfaceXright");
    bcPfaceXleft  = config.read < int >("bcPfaceXleft");
    bcPfaceYright = config.read < int >("bcPfaceYright");
    bcPfaceYleft  = config.read < int >("bcPfaceYleft");
    bcPfaceZright = config.read < int >("bcPfaceZright");
    bcPfaceZleft  = config.read < int >("bcPfaceZleft");




  }
  TrackParticleID = new bool[ns];
  array_bool TrackParticleID0 = config.read < array_bool > ("TrackParticleID");
  TrackParticleID[0] = TrackParticleID0.a;
  if (ns > 1)
    TrackParticleID[1] = TrackParticleID0.b;
  if (ns > 2)
    TrackParticleID[2] = TrackParticleID0.c;
  if (ns > 3)
    TrackParticleID[3] = TrackParticleID0.d;
  if (ns > 4)
    TrackParticleID[4] = TrackParticleID0.e;
  if (ns > 5)
    TrackParticleID[5] = TrackParticleID0.f;

  } catch (ConfigFile::key_not_found k) {
    std::cout << " ERROR: Key not found = " << k.key.c_str() << std::endl;
    abort();
  }

}
/*! Read the collective information from the RESTART file in HDF5 format There are three restart status: restart_status = 0 ---> new inputfile restart_status = 1 ---> RESTART and restart and result directories does not coincide restart_status = 2 ---> RESTART and restart and result directories coincide */
int Collective::ReadRestart(string inputfile) {
  restart_status = 1;
  // hdf stuff 
  hid_t file_id;
  hid_t dataset_id;
  herr_t status;
  // Open the setting file for the restart.
  file_id = H5Fopen((inputfile + "/settings.hdf").c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
  if (file_id < 0) {
    cout << "couldn't open file: " << inputfile << endl;
    return -1;
  }

  // read c
  dataset_id = H5Dopen2(file_id, "/collective/c", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &c);
  status = H5Dclose(dataset_id);

  // read Lx 
  dataset_id = H5Dopen2(file_id, "/collective/Lx", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &Lx);
  status = H5Dclose(dataset_id);
  // read Ly 
  dataset_id = H5Dopen2(file_id, "/collective/Ly", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &Ly);
  status = H5Dclose(dataset_id);
  // read Lz 
  dataset_id = H5Dopen2(file_id, "/collective/Lz", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &Lz);
  status = H5Dclose(dataset_id);
  // read x_center
  dataset_id = H5Dopen2(file_id, "/collective/x_center", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &x_center);
  status = H5Dclose(dataset_id);
  // read y_center
  dataset_id = H5Dopen2(file_id, "/collective/y_center", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &y_center);
  status = H5Dclose(dataset_id);
  // read z_center
  dataset_id = H5Dopen2(file_id, "/collective/z_center", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &z_center);
  status = H5Dclose(dataset_id);
  // read L_square
  dataset_id = H5Dopen2(file_id, "/collective/L_square", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &L_square);
  status = H5Dclose(dataset_id);
  // read nxc
  dataset_id = H5Dopen2(file_id, "/collective/Nxc", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &nxc);
  status = H5Dclose(dataset_id);
  // read nyc 
  dataset_id = H5Dopen2(file_id, "/collective/Nyc", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &nyc);
  status = H5Dclose(dataset_id);
  // read nyc 
  dataset_id = H5Dopen2(file_id, "/collective/Nzc", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &nzc);
  status = H5Dclose(dataset_id);
  // read ns
  dataset_id = H5Dopen2(file_id, "/collective/Ns", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &ns);
  status = H5Dclose(dataset_id);


  /*! Boundary condition information */
  // read EMfaceXleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/EMfaceXleft", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcEMfaceXleft);
  status = H5Dclose(dataset_id);
  // read EMfaceXright
  dataset_id = H5Dopen2(file_id, "/collective/bc/EMfaceXright", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcEMfaceXright);
  status = H5Dclose(dataset_id);
  // read EMfaceYleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/EMfaceYleft", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcEMfaceYleft);
  status = H5Dclose(dataset_id);
  // read EMfaceYright
  dataset_id = H5Dopen2(file_id, "/collective/bc/EMfaceYright", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcEMfaceYright);
  status = H5Dclose(dataset_id);
  // read EMfaceZleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/EMfaceZleft", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcEMfaceZleft);
  status = H5Dclose(dataset_id);
  // read EMfaceZright
  dataset_id = H5Dopen2(file_id, "/collective/bc/EMfaceZright", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcEMfaceZright);
  status = H5Dclose(dataset_id);

  // read PHIfaceXleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/PHIfaceXleft", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPHIfaceXleft);
  status = H5Dclose(dataset_id);
  // read PHIfaceXright
  dataset_id = H5Dopen2(file_id, "/collective/bc/PHIfaceXright", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPHIfaceXright);
  status = H5Dclose(dataset_id);
  // read PHIfaceYleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/PHIfaceYleft", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPHIfaceYleft);
  status = H5Dclose(dataset_id);
  // read PHIfaceYright
  dataset_id = H5Dopen2(file_id, "/collective/bc/PHIfaceYright", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPHIfaceYright);
  status = H5Dclose(dataset_id);
  // read PHIfaceZleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/PHIfaceZleft", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPHIfaceZleft);
  status = H5Dclose(dataset_id);
  // read PHIfaceZright
  dataset_id = H5Dopen2(file_id, "/collective/bc/PHIfaceZright", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPHIfaceZright);
  status = H5Dclose(dataset_id);

  // read PfaceXleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/PfaceXleft", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPfaceXleft);
  status = H5Dclose(dataset_id);
  // read PfaceXright
  dataset_id = H5Dopen2(file_id, "/collective/bc/PfaceXright", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPfaceXright);
  status = H5Dclose(dataset_id);
  // read PfaceYleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/PfaceYleft", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPfaceYleft);
  status = H5Dclose(dataset_id);
  // read PfaceYright
  dataset_id = H5Dopen2(file_id, "/collective/bc/PfaceYright", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPfaceYright);
  status = H5Dclose(dataset_id);
  // read PfaceZleft
  dataset_id = H5Dopen2(file_id, "/collective/bc/PfaceZleft", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPfaceZleft);
  status = H5Dclose(dataset_id);
  // read PfaceZright
  dataset_id = H5Dopen2(file_id, "/collective/bc/PfaceZright", H5P_DEFAULT); // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &bcPfaceZright);
  status = H5Dclose(dataset_id);
  // allocate fields depending on species
  npcelx = new int[ns];
  npcely = new int[ns];
  npcelz = new int[ns];
  qom = new double[ns];
  uth = new double[ns];
  vth = new double[ns];
  wth = new double[ns];
  u0 = new double[ns];
  v0 = new double[ns];
  w0 = new double[ns];
  // read data from species0, species 1, species2,...
  string *name_species = new string[ns];
  stringstream *ss = new stringstream[ns];

  for (int i = 0; i < ns; i++) {
    ss[i] << i;
    name_species[i] = "/collective/species_" + ss[i].str() + "/";
  }
  // npcelx for different species
  for (int i = 0; i < ns; i++) {
    dataset_id = H5Dopen2(file_id, (name_species[i] + "Npcelx").c_str(), H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &npcelx[i]);
    status = H5Dclose(dataset_id);
  }
  // npcely for different species
  for (int i = 0; i < ns; i++) {
    dataset_id = H5Dopen2(file_id, (name_species[i] + "Npcely").c_str(), H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &npcely[i]);
    status = H5Dclose(dataset_id);
  }
  // npcelz for different species
  for (int i = 0; i < ns; i++) {
    dataset_id = H5Dopen2(file_id, (name_species[i] + "Npcelz").c_str(), H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &npcelz[i]);
    status = H5Dclose(dataset_id);
  }
  // qom for different species
  for (int i = 0; i < ns; i++) {
    dataset_id = H5Dopen2(file_id, (name_species[i] + "qom").c_str(), H5P_DEFAULT);  // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &qom[i]);
    status = H5Dclose(dataset_id);
  }
  /*! not needed for restart * */
  for (int i = 0; i < ns; i++)
    uth[i] = 0.0;
  for (int i = 0; i < ns; i++)
    vth[i] = 0.0;
  for (int i = 0; i < ns; i++)
    wth[i] = 0.0;
  for (int i = 0; i < ns; i++)
    u0[i] = 0.0;
  for (int i = 0; i < ns; i++)
    v0[i] = 0.0;
  for (int i = 0; i < ns; i++)
    w0[i] = 0.0;
  // verbose on
  verbose = 1;


  // if RestartDirName == SaveDirName overwrite dt,Th,Smooth (append to old hdf files)
  if (RestartDirName == SaveDirName) {
    restart_status = 2;
    // read dt
    dataset_id = H5Dopen2(file_id, "/collective/Dt", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &dt);
    status = H5Dclose(dataset_id);
    // read th 
    dataset_id = H5Dopen2(file_id, "/collective/Th", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &th);
    status = H5Dclose(dataset_id);
    // read Smooth
    dataset_id = H5Dopen2(file_id, "/collective/Smooth", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &Smooth);
    status = H5Dclose(dataset_id);
    // read Nvolte
    dataset_id = H5Dopen2(file_id, "/collective/Nvolte", H5P_DEFAULT); // HDF 1.8.8
    status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &Nvolte);
    status = H5Dclose(dataset_id);
  }

  status = H5Fclose(file_id);


  // read last cycle (not from settings, but from restart0.hdf)

  file_id = H5Fopen((inputfile + "/restart0.hdf").c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
  if (file_id < 0) {
    cout << "couldn't open file: " << inputfile << endl;
    return -1;
  }

  dataset_id = H5Dopen2(file_id, "/last_cycle", H5P_DEFAULT);  // HDF 1.8.8
  status = H5Dread(dataset_id, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, &last_cycle);
  status = H5Dclose(dataset_id);
  status = H5Fclose(file_id);

  // deallocate
  delete[]name_species;
  delete[]ss;

  return (0);
}
/*! constructor */
Collective::Collective(int argc, char **argv) {
  SOLINIT1     = false;
  RESTART1     = false;
  StaticField  = false;
  initfile  = "dummy-Fields_00000.h5";
  if (argc < 2) {
    inputfile = "inputfile";
  }
  else if (argc < 3) {
    inputfile = argv[1];
  }
  else if (argc < 4) {

    if (strcmp(argv[1], "restart") == 0) {
      inputfile = argv[2];
      RESTART1 = true;
    }
    else if (strcmp(argv[1], "solinit") == 0) {
      inputfile = argv[2];
      SOLINIT1 = true;
    }
    else if (strcmp(argv[1], "staticfield") == 0) {
      inputfile = argv[2];
      SOLINIT1    = true;
      StaticField = true;
    }

  }
  else {
    cout << "Error: syntax error in mpirun arguments. Did you mean to 'restart' or 'soliniti' ?" << endl;
    return;
  }

  ReadInput(inputfile);

  times = newArr2(double, 10, ntimes);
  if (timeFile != "none")
	  ReadTimeHistory();

  /*! fourpi = 4 greek pi */
  fourpi = 16.0 * atan(1.0);
  /*! dx = space step - X direction */
  dx = Lx / (double) nxc;
  /*! dy = space step - Y direction */
  dy = Ly / (double) nyc;
  /*! dz = space step - Z direction */
  dz = Lz / (double) nzc;
  /*! npcel = number of particles per cell */
  npcel = new int[ns];
  /*! np = number of particles of different species */
  np = new long[ns];
  /*! npMax = maximum number of particles of different species */
  npMax = new long[ns];

  for (int i = 0; i < ns; i++) {
    npcel[i] = npcelx[i] * npcely[i] * npcelz[i];
    np[i] = npcel[i] * (nxc/XLEN) * (nyc/YLEN) * (nzc/ZLEN);
    npMax[i] = (long) (NpMaxNpRatio * np[i]);
  }

  if (TP_ns > 0) {
    TP_npcel = new int[TP_ns];
    /*! np = number of particles of different species */
    TP_np = new long[TP_ns];
    /*! npMax = maximum number of particles of different species */
    TP_npMax = new long[TP_ns];

  }

  for (int i = 0; i < TP_ns; i++) {
    TP_npcel[i] = TP_npcelx[i] * TP_npcely[i] * TP_npcelz[i];
    TP_np[i] = TP_npcel[i] * (nxc/XLEN) * (nyc/YLEN) * (nzc/ZLEN);
    TP_npMax[i] = (long) (NpMaxNpRatio * TP_np[i]);
  }



}

/*! destructor */
Collective::~Collective() {
  delete[]np;
  delete[]npcel;
  delete[]npcelx;
  delete[]npcely;
  delete[]npcelz;
  delete[]npcelx_inj;
  delete[]npcely_inj;
  delete[]npcelz_inj;
  delete[]npMax;
  delete[]qom;

  delete[]uth;
  delete[]vth;
  delete[]wth;

  delete[]u0;
  delete[]v0;
  delete[]w0;

  delete[]x_center_inj;
  delete[]y_center_inj;
  delete[]z_center_inj;
  delete[]L_square_inj;

  delete[]u0_inj;
  delete[]v0_inj;
  delete[]w0_inj;
  delete[]uth_inj;
  delete[]vth_inj;
  delete[]wth_inj;

  delete[]TrackParticleID;

  delete[]rhoINIT;
  delete[]rhoINJECT;

}
/*! Print Simulation Parameters */
void Collective::Print() {
  cout << endl;
  cout << "Simulation Parameters" << endl;
  cout << "---------------------" << endl;
  cout << "Number of species    = " << ns << endl;
  for (int i = 0; i < ns; i++)
    cout << "Number of particles per proc of species " << i << " = " << np[i] << "\t (MAX = " << npMax[i] << ")" << "  QOM = " << qom[i] << endl;
  cout << "x-Length                 = " << Lx << endl;
  cout << "y-Length                 = " << Ly << endl;
  cout << "z-Length                 = " << Lz << endl;
  cout << "Number of cells (x)      = " << nxc << endl;
  cout << "Number of cells (y)      = " << nyc << endl;
  cout << "Number of cells (z)      = " << nzc << endl;
  cout << "Time step                = " << dt << endl;
  cout << "Number of cycles         = " << ncycles << endl;
  cout << "Results saved in  : " << SaveDirName << endl;
  cout << "Case type         : " << Case << endl;
  cout << "Scheme for discretization: "<< Scheme << endl;
  cout << "Simulation name   : " << SimName << endl;
  cout << "Poisson correction: " << PoissonCorrection << endl;
  cout << "Gauss correction  : " << GaussCorrection;
  if (GaussCorrection == "global")
    cout << " (epsilon = " << GaussEpsilon << ", gamma = " << GaussGamma << ", max shift = " << GaussMaxShift << " cell)";
  cout << endl;
  if (GaussCorrection == "global" && ChargeConserving)
    cout << "WARNING: GaussCorrection = global and ChargeConserving = true: two position corrections are active" << endl;
  cout << "---------------------" << endl;
  cout << "Check Simulation Constraints" << endl;
  cout << "---------------------" << endl;
  cout << "Accuracy Constraint:  " << endl;
  for (int i = 0; i < ns; i++) {
    cout << "u_th < dx/dt species " << i << ".....";
    if (uth[i] < (dx / dt))
      cout << "OK" << endl;
    else
      cout << "NOT SATISFIED. STOP THE SIMULATION." << endl;

    cout << "v_th < dy/dt species " << i << "......";
    if (vth[i] < (dy / dt))
      cout << "OK" << endl;
    else
      cout << "NOT SATISFIED. STOP THE SIMULATION." << endl;
  }
  cout << endl;
  cout << "Finite Grid Stability Constraint:  ";
  cout << endl;
  for (int is = 0; is < ns; is++) {
    if (uth[is] * dt / dx > .1)
      cout << "OK u_th*dt/dx (species " << is << ") = " << uth[is] * dt / dx << " > .1" << endl;
    else
      cout << "WARNING.  u_th*dt/dx (species " << is << ") = " << uth[is] * dt / dx << " < .1" << endl;

    if (vth[is] * dt / dy > .1)
      cout << "OK v_th*dt/dy (species " << is << ") = " << vth[is] * dt / dy << " > .1" << endl;
    else
      cout << "WARNING. v_th*dt/dy (species " << is << ") = " << vth[is] * dt / dy << " < .1"  << endl;

  }


}
/*! Print Simulation Parameters */
void Collective::save() {
  string temp;
  temp = SaveDirName + "/SimulationData.txt";
  ofstream my_file(temp.c_str());
  my_file << "---------------------------" << endl;
  my_file << "-  Simulation Parameters  -" << endl;
  my_file << "---------------------------" << endl;

  my_file << "Number of species    = " << ns << endl;
  for (int i = 0; i < ns; i++)
    my_file << "Number of particles per proc of species " << i << " = " << np[i] << "\t (MAX = " << npMax[i] << ")" << "  QOM = " << qom[i] << endl;
  my_file << "---------------------------" << endl;
  my_file << "x-Length                 = " << Lx << endl;
  my_file << "y-Length                 = " << Ly << endl;
  my_file << "z-Length                 = " << Lz << endl;
  my_file << "Number of cells (x)      = " << nxc << endl;
  my_file << "Number of cells (y)      = " << nyc << endl;
  my_file << "Number of cells (z)      = " << nzc << endl;
  my_file << "---------------------------" << endl;
  my_file << "Time step                = " << dt << endl;
  my_file << "Number of cycles         = " << ncycles << endl;
  my_file << "ndump field              = " << DiagnosticsOutputCycle << endl;
  my_file << "ndump particles          = " << ParticlesOutputCycle << endl;
  my_file << "ndump downsampled particles = " << ParticlesDownsampleOutputCycle << endl;
  my_file << "---------------------------" << endl;
  for (int is = 0; is < ns; is++){
    my_file << "rho init species   " << is << " = " << rhoINIT[is] << endl;
    my_file << "rho inject species " << is << " = " << rhoINJECT[is]  << endl;
  }
  my_file << "current sheet thickness  = " << delta << endl;
  my_file << "B0x                      = " << B0x << endl;
  my_file << "BOy                      = " << B0y << endl;
  my_file << "B0z                      = " << B0z << endl;
  my_file << "---------------------------" << endl;
  my_file << "Smooth                   = " << Smooth << endl;
  my_file << "GMRES error tolerance    = " << GMREStol << endl;
  my_file << "CG error tolerance       = " << CGtol << endl;
  my_file << "Mover error tolerance    = " << NiterMover << endl;
  my_file << "---------------------------" << endl;
  my_file << "Results saved in: " << SaveDirName << endl;
  my_file << "Restart saved in: " << RestartDirName << endl;
  my_file << "---------------------" << endl;
  my_file.close();

}


/* Read Time History */
void Collective::ReadTimeHistory(){
	// Example of time fixed input


        string linea;
		ifstream myfile(timeFile.c_str());

		for (int ifield = 0; ifield < 10; ifield++){
			myfile >> linea;
			//cout << "reading " << linea <<endl;
		}
		for(int it = 0; it < ntimes; it++){
		   for(int ifield = 0; ifield<10; ifield++){
			// read first line
			myfile >> times[ifield][it];
		   }

			//cout << "time read = " << times[0][it]<< "  Bx"<< times[1][it] <<endl;
		}
	  myfile.close();
}
/*! Time interpolation */
double *& Collective::getTimes(double time) {
	int myit = 1;

	for (int it = 0; it < ntimes-1; it++){
	if(times[0][it] < time)
		myit= it+1;
	}

    //cout << "time "<< time<< " it="<< myit<<" times(it)=  " << times[0][myit] << endl;
	for(int ifield = 0; ifield<10; ifield++){
		if(time<times[0][ntimes-1])
		times_at_time[ifield] = (times[ifield][myit]*(time - times[0][myit-1]) + times[ifield][myit-1]*(times[0][myit] -time)) / (times[0][myit] - times[0][myit-1]);
	else
		times_at_time[ifield] = times[ifield][ntimes-1];
	}
  return (times_at_time);
}
/*! get the physical space dimensions */
int Collective::getDim() {
  return (dim);
}
/*! get Lx */
double Collective::getLx() {
  return (Lx);
}
/*! get Ly */
double Collective::getLy() {
  return (Ly);
}
/*! get Lz */
double Collective::getLz() {
  return (Lz);
}
/*! get x_center */
double Collective::getx_center() {
  return (x_center);
}
/*! get y_center */
double Collective::gety_center() {
  return (y_center);
}
/*! get z_center */
double Collective::getz_center() {
  return (z_center);
}
/*! get L_square */
double Collective::getL_square() {
  return (L_square);
}

/*!Test Particles: get x_center */
double Collective::getTP_x_center(int is) {
  return (TP_x_center[is]);
}
/*!Test Particles: get y_center */
double Collective::getTP_y_center(int is) {
  return (TP_y_center[is]);
}
/*!Test Particles: get z_center */
double Collective::getTP_z_center(int is) {
  return (TP_z_center[is]);
}
/*!Test Particles: get L_square */
double Collective::getTP_L_square(int is) {
  return (TP_L_square[is]);
}
/*! get x_center */
double Collective::getx_center_inj(int ind) {
  return (x_center_inj[ind]);
}
double Collective::getx_center_inj2(int ind) {
  return (x_center_inj2[ind]);
}
/*! get y_center */
double Collective::gety_center_inj(int ind) {
  return (y_center_inj[ind]);
}
double Collective::gety_center_inj2(int ind) {
  return (y_center_inj2[ind]);
}
/*! get z_center */
double Collective::getz_center_inj(int ind) {
  return (z_center_inj[ind]);
}
double Collective::getz_center_inj2(int ind) {
  return (z_center_inj2[ind]);
}
/*! get L_square */
double Collective::getL_square_inj(int ind) {
  return (L_square_inj[ind]);
}
double Collective::getL_square_inj2(int ind) {
  return (L_square_inj2[ind]);
}
double Collective::getcoilD(){
        return(coilD);
}
/** get CoilSpacing */
double Collective::getcoilSpacing(){
        return(coilSpacing);
}
/** get CoilThickness */
double Collective::getcoilThickness(){
        return(coilThickness);
}
/*! get nxc */
int Collective::getNxc() {
  return (nxc);
}
/*! get nyx */
int Collective::getNyc() {
  return (nyc);
}
/*! get nzc */
int Collective::getNzc() {
  return (nzc);
}
/*! get dx */
double Collective::getDx() {
  return (dx);
}
/*! get dy */
double Collective::getDy() {
  return (dy);
}
/*! get dz */
double Collective::getDz() {
  return (dz);
}
/*! get the light speed */
double Collective::getC() {
  return (c);
}
/*! get the time step */
double Collective::getDt() {
  return (dt);
}
/*! get the decentering parameter */
double Collective::getTh() {
  return (th);
}
/*! get the smooth parameter */
double Collective::getSmooth() {
  return (Smooth);
}
/*! get the smooth parameter */
string Collective::getSmoothType() {
  return (SmoothType);
}
/*! get the smooth parameter */
int Collective::getSmoothCycle() {
  return (SmoothCycle);
}
/*! get the smooth parameter Nvolte */
int Collective::getNvolte() {
  return (Nvolte);
}

/*! get the number of time cycles */
int Collective::getNcycles() {
  return (ncycles);
}

/*! get the number of time cycles */
int Collective::getCycleStopInject() {
  return (CycleStopInject);
}
/*! get the number of species */
int Collective::getNs() {
  return (ns);
}
/*! get the number of particles per cell for species nspecies */
int Collective::getNpcel(int nspecies) {
  return (npcel[nspecies]);
}

/*! get the number of particles per cell for species nspecies - direction X */
int Collective::getNpcelx(int nspecies) {
  return (npcelx[nspecies]);
}
/*! get the number of particles per cell for species nspecies - direction Y */
int Collective::getNpcely(int nspecies) {
  return (npcely[nspecies]);
}
/*! get the number of particles per cell for species nspecies for injection- direction Z */
int Collective::getNpcelz(int nspecies) {
  return (npcelz[nspecies]);
}

/*! get the number of particles per cell for species nspecies for injection- direction X */
int Collective::getNpcelx_inj(int nspecies) {
  return (npcelx_inj[nspecies]);
}
/*! get the number of particles per cell for species nspecies for injection- direction Y */
int Collective::getNpcely_inj(int nspecies) {
  return (npcely_inj[nspecies]);
}
/*! get the number of particles per cell for species nspecies - direction Z */
int Collective::getNpcelz_inj(int nspecies) {
  return (npcelz_inj[nspecies]);
}

/*! get the number of particles for different species */
long Collective::getNp(int nspecies) {
  return (np[nspecies]);
}
/*! get maximum number of particles for different species */
long Collective::getNpMax(int nspecies) {
  return (npMax[nspecies]);
}
double Collective::getNpMaxNpRatio() {
  return (NpMaxNpRatio);
}
/*! get charge to mass ratio for different species */
double Collective::getQOM(int nspecies) {
  return (qom[nspecies]);
}
/*! get the background density for GEM challenge */
double Collective::getRHOinit(int nspecies) {
  return (rhoINIT[nspecies]);
}
/*! get the background density for GEM challenge */
double Collective::getRHOinject(int nspecies){
  return(rhoINJECT[nspecies]);
}
/*! get thermal velocity - Direction X */
double Collective::getUth(int nspecies) {
  return (uth[nspecies]);
}
/*! get thermal velocity - Direction Y */
double Collective::getVth(int nspecies) {
  return (vth[nspecies]);
}
/*! get thermal velocity - Direction Z */
double Collective::getWth(int nspecies) {
  return (wth[nspecies]);
}
/*! get beam velocity - Direction X */
double Collective::getU0(int nspecies) {
  return (u0[nspecies]);
}
/*! get beam velocity - Direction Y */
double Collective::getV0(int nspecies) {
  return (v0[nspecies]);
}
/*! get beam velocity - Direction Z */
double Collective::getW0(int nspecies) {
  return (w0[nspecies]);
}
/*! get second beam velocity - Direction X */
double Collective::getU1(int nspecies) {
  return (u1[nspecies]);
}
/*! get second beam velocity - Direction Y */
double Collective::getV1(int nspecies) {
  return (v1[nspecies]);
}
/*! get second beam velocity - Direction Z */
double Collective::getW1(int nspecies) {
  return (w1[nspecies]);
}
/*! get thermal velocity - Direction X */
double Collective::getUth1(int nspecies) {
  return (uth1[nspecies]);
}
/*! get thermal velocity - Direction Y */
double Collective::getVth1(int nspecies) {
  return (vth1[nspecies]);
}
/*! get thermal velocity - Direction Z */
double Collective::getWth1(int nspecies) {
  return (wth1[nspecies]);
}
/*! get thermal velocity for injection- Direction X */
double Collective::getUth_inj(int nspecies) {
  return (uth_inj[nspecies]);
}
/*! get thermal velocity for injection- Direction Y */
double Collective::getVth_inj(int nspecies) {
  return (vth_inj[nspecies]);
}
/*! get thermal velocity for injection- Direction Z */
double Collective::getWth_inj(int nspecies) {
  return (wth_inj[nspecies]);
}
/*! get beam velocity for injection- Direction X */
double Collective::getU0_inj(int nspecies) {
  return (u0_inj[nspecies]);
}
double Collective::getU0_inj2(int nspecies) {
  return (u0_inj2[nspecies]);
}
/*! get beam velocity for injection- Direction Y */
double Collective::getV0_inj(int nspecies) {
  return (v0_inj[nspecies]);
}
double Collective::getV0_inj2(int nspecies) {
  return (v0_inj2[nspecies]);
}
/*! get beam velocity for injection- Direction Z */
double Collective::getW0_inj(int nspecies) {
  return (w0_inj[nspecies]);
}
double Collective::getW0_inj2(int nspecies) {
  return (w0_inj2[nspecies]);
}

/*! Test particles: get the number of species */
int Collective::getTP_Ns() {
  return (TP_ns);
}
/*! Test particles: get the number of particles per cell for species nspecies */
int Collective::getTP_Npcel(int nspecies) {
  return (TP_npcel[nspecies]);
}
/*! Test particles: get the number of particles per cell for species nspecies - direction X */
int Collective::getTP_Npcelx(int nspecies) {
  return (TP_npcelx[nspecies]);
}
/*! Test particles: get the number of particles per cell for species nspecies - direction Y */
int Collective::getTP_Npcely(int nspecies) {
  return (TP_npcely[nspecies]);
}
/*! Test particles: get the number of particles per cell for species nspecies - direction Z */
int Collective::getTP_Npcelz(int nspecies) {
  return (TP_npcelz[nspecies]);
}
/*! Test particles: get the number of particles for different species */
long Collective::getTP_Np(int nspecies) {
  return (TP_np[nspecies]);
}
/*! Test particles: get maximum number of particles for different species */
long Collective::getTP_NpMax(int nspecies) {
  return (TP_npMax[nspecies]);
}
/*! Test particles: get charge to mass ratio for different species */
double Collective::getTP_QOM(int nspecies) {
  return (TP_qom[nspecies]);
}
/*! Test particles: get the background density for GEM challenge */
double Collective::getTP_RHOinit(int nspecies) {
  return (TP_rhoINIT[nspecies]);
}
/*! Test particles: get thermal velocity - Direction X */
double Collective::getTP_Uth(int nspecies) {
  return (TP_uth[nspecies]);
}
/*! Test particles: get thermal velocity - Direction Y */
double Collective::getTP_Vth(int nspecies) {
  return (TP_vth[nspecies]);
}
/*! Test particles: get thermal velocity - Direction Z */
double Collective::getTP_Wth(int nspecies) {
  return (TP_wth[nspecies]);
}
/*! Test particles: get beam velocity - Direction X */
double Collective::getTP_U0(int nspecies) {
  return (TP_u0[nspecies]);
}
/*! Test particles: get beam velocity - Direction Y */
double Collective::getTP_V0(int nspecies) {
  return (TP_v0[nspecies]);
}
/*! Test particles: get beam velocity - Direction Z */
double Collective::getTP_W0(int nspecies) {
  return (TP_w0[nspecies]);
}
/*! get Boundary Condition Particles: FaceXright */
int Collective::getBcPfaceXright() {
  return (bcPfaceXright);
}
/*! get Boundary Condition Particles: FaceXleft */
int Collective::getBcPfaceXleft() {
  return (bcPfaceXleft);
}
/*! get Boundary Condition Particles: FaceYright */
int Collective::getBcPfaceYright() {
  return (bcPfaceYright);
}
/*! get Boundary Condition Particles: FaceYleft */
int Collective::getBcPfaceYleft() {
  return (bcPfaceYleft);
}
/*! get Boundary Condition Particles: FaceZright */
int Collective::getBcPfaceZright() {
  return (bcPfaceZright);
}
/*! get Boundary Condition Particles: FaceZleft */
int Collective::getBcPfaceZleft() {
  return (bcPfaceZleft);
}
/*! get Boundary Condition Electrostatic Potential: FaceXright */
int Collective::getBcPHIfaceXright() {
  return (bcPHIfaceXright);
}
/*! get Boundary Condition Electrostatic Potential:FaceXleft */
int Collective::getBcPHIfaceXleft() {
  return (bcPHIfaceXleft);
}
/*! get Boundary Condition Electrostatic Potential:FaceYright */
int Collective::getBcPHIfaceYright() {
  return (bcPHIfaceYright);
}
/*! get Boundary Condition Electrostatic Potential:FaceYleft */
int Collective::getBcPHIfaceYleft() {
  return (bcPHIfaceYleft);
}
/*! get Boundary Condition Electrostatic Potential:FaceZright */
int Collective::getBcPHIfaceZright() {
  return (bcPHIfaceZright);
}
/*! get Boundary Condition Electrostatic Potential:FaceZleft */
int Collective::getBcPHIfaceZleft() {
  return (bcPHIfaceZleft);
}
/*! get Boundary Condition EM Field: FaceXright */
int Collective::getBcEMfaceXright() {
  return (bcEMfaceXright);
}
/*! get Boundary Condition EM Field: FaceXleft */
int Collective::getBcEMfaceXleft() {
  return (bcEMfaceXleft);
}
/*! get Boundary Condition EM Field: FaceYright */
int Collective::getBcEMfaceYright() {
  return (bcEMfaceYright);
}
/*! get Boundary Condition EM Field: FaceYleft */
int Collective::getBcEMfaceYleft() {
  return (bcEMfaceYleft);
}
/*! get Boundary Condition EM Field: FaceZright */
int Collective::getBcEMfaceZright() {
  return (bcEMfaceZright);
}
/*! get Boundary Condition EM Field: FaceZleft */
int Collective::getBcEMfaceZleft() {
  return (bcEMfaceZleft);
}
/*! Get GEM Challenge parameters */
double Collective::getDelta() {
  return (delta);
}
int Collective::getDeltaBCtype() {
  return (deltaBCtype);
}
double Collective::getB0x() {
  return (B0x);
}
double Collective::getB0y() {
  return (B0y);
}
double Collective::getB0z() {
  return (B0z);
}
double Collective::getB1x(){
  return (B1x);
}
double Collective::getB1y(){
  return (B1y);
}
double Collective::getB1z(){
  return (B1z);
}

double Collective::getB0x_ext() {
  return (B0x_ext);
}
double Collective::getB0y_ext() {
  return (B0y_ext);
}
double Collective::getB0z_ext() {
  return (B0z_ext);
}

double Collective::getE0x() {
  return (E0x);
}
double Collective::getE0y() {
  return (E0y);
}
double Collective::getE0z() {
  return (E0z);
}
double Collective::getE0x_ext() {
  return (E0x_ext);
}
double Collective::getE0y_ext() {
  return (E0y_ext);
}
double Collective::getE0z_ext() {
  return (E0z_ext);
}
double Collective::getTimeScale() {
  return (TimeScale);
}
string Collective::getTimeFile() {
  return (timeFile);
}
/*! get the boolean value for verbose results */
bool Collective::getVerbose() {
  return (verbose);
}
/*! Get number of custom parameters */
int Collective::getNparam() {
  return (nparam);
}
/*! Get a custom parameter */
double Collective::getInputParam(int in) {
  return (input_param[in]);
}/*! get the boolean value for TrackParticleID */
bool Collective::getTrackParticleID(int nspecies) {
  return (TrackParticleID[nspecies]);
}
int Collective::getRestart_status() {
  return (restart_status);
}
/*! get SaveDirName */
string Collective::getSaveDirName() {
  return (SaveDirName);
}
/*! get RestartDirName */
string Collective::getRestartDirName() {
  return (RestartDirName);
}
/*! get inputfile */
string Collective::getinputfile() {
  return (inputfile);
}
/*! get initfile */
string Collective::getinitfile() {
  return (initfile);
}
/*! get Case type */
string Collective::getCase() {
  return (Case);
}
/*! get Scheme type */
string Collective::getScheme() {
  return (Scheme);
}
/*! get Case type */
string Collective::getInnerObject() {
  return (InnerObject);
}
/*! get Particle initialization type */
string Collective::getPartInit() {
  return (PartInit);
}
/*! get Particle injection type */
string Collective::getPartInj() {
  return (PartInj);
}
/*! get simulation name */
string Collective::getSimName() {
  return (SimName);
}
/*! get output writing method */
string Collective::getWriteMethod() {
  return (wmethod);
}
/*! get Poisson correction flag */
string Collective::getPoissonCorrection() {
  return (PoissonCorrection);
}
/*! get probes file name */
string Collective::getProbesFile() {
  return (probesFile);
}
/*! get test ID file name */
string Collective::getTestIDfile() {
  return (testIDfile);
}
/*! get test ID file name */
string Collective::getSameKineticEnergy(){
  return (sameKineticEnergy);
}
/*! get initial solution flag */
bool Collective::getSolInit() {
  return (SolInit);
}
/*! get static field flag */
bool Collective::getStaticField() {
  return (StaticField);
}
/*! get last_cycle */
int Collective::getLast_cycle() {
  return (last_cycle);
}
/*! get last_cycle */
int Collective::getCurrent_cycle() {
  return (current_cycle);
}
/*! set current_cycle */
void Collective::setCurrent_cycle(int cycle) {
  current_cycle = cycle;
}
/*! get the velocity of injection of the plasma from the wall */
double Collective::getVinj(int is) {
  return (Vinj[is]);
}
/*! get the converging tolerance for CG solver */
double Collective::getCGtol() {
  return (CGtol);
}
/*! get the converging tolerance for GMRES solver */
double Collective::getGMREStol() {
  return (GMREStol);
}
/*! get the converging tolerance for GMRES solver */
double Collective::getPOISStol() {
  return (POISStol);
}
/*! get the numbers of iteration for the GMRES Solver */
int Collective::getNiterGMRES() {
  return (NiterGMRES);
}
/*! get the numbers of iteration for the PC mover */
int Collective::getNiterMover() {
  return (NiterMover);
}
/*! get CFL Partocle Mover */
bool Collective::getCFL_Particle() {
  return (CFL_Particle);
}
/*! condition to save heat flux tensor*/
bool Collective::getSaveHeatFluxTensor() {
  return (SaveHeatFluxTensor);
}
/*! output of fields */
int Collective::getFieldOutputCycle() {
  return (FieldOutputCycle);
}
/*! burst output window */
int Collective::getBurstOutput() {
  return (BurstOutput);
}
/*! output of particles */
int Collective::getParticlesOutputCycle() {
  return (ParticlesOutputCycle);
}
/*! output of downsampled particles */
int Collective::getParticlesDownsampleOutputCycle() {
  return (ParticlesDownsampleOutputCycle);
}
/*! particle downsampling factor */
int Collective::getParticlesDownsampleFactor() {
  return (ParticlesDownsampleFactor);
}
/*! particle distribution output cycle */
int Collective::getDistOutputCycle() {
  return (DistOutputCycle);
}
/*! particle distribution nbins */
int Collective::getDistNbins() {
  return (DistNbins);
}
/*! particle distribution min vel */
double Collective::getDistMinVel() {
  return (DistMinVel);
}
/*! particle distribution max vel */
double Collective::getDistMaxVel() {
  return (DistMaxVel);
}
/*! VDF output cycle (0 = off) */
int Collective::getVDFOutputCycle() {
  return (VDFOutputCycle);
}
/*! output of test particles */
int Collective::getTestParticlesOutputCycle() {
  return (TestParticlesOutputCycle);
}
/*! restart cycle */
int Collective::getRestartOutputCycle() {
  return (RestartOutputCycle);
}
/*! output of fields */
int Collective::getDiagnosticsOutputCycle() {
  return (DiagnosticsOutputCycle);
}
/*! output of virtual probes */
int Collective::getVirtualProbesOutputCycle() {
  return (VirtualProbesOutputCycle);
}
/*! Cylindrical coordinates */
int Collective::getCylindrical() {
  return Cylindrical;
}
/*! Lagrangian reference frame */
int Collective::getLagrangian() {
  return Lagrangian;
}

/* Lambda damping */
string Collective::getLambdaDamping() {
  return LambdaDamping;
}
/* Lambda damping */
string Collective::getLambdaRemoval() {
  return LambdaRemoval;
}
/* Lambda repopulator */
string Collective::getLambdaRepopulator() {
  return LambdaRepopulator;
}
/* Lambda damping */
string Collective::getLambdaField() {
  return LambdaField;
}

/*! get Gavity as external field form input file E_ext */
bool Collective::getGravity() {
  return (Gravity);
}

/*! Return the bulk velocity */
double Collective::getUbulk() { return u_bulk; }
double Collective::getVbulk() { return v_bulk; }
double Collective::getWbulk() { return w_bulk; }
/*! Get if the total current has to be zero */
int Collective::getZeroCurrent() {return zeroCurrent;}
double Collective::getMemPartGb() { return MemPartGb; }

double Collective::getFac_maxNP() { return Fac_maxNP; }
double Collective::getFac_injNP() { return Fac_injNP; }

int    Collective::getNP_inj(int is) {return NP_inj[is];}
double Collective::getQP_inj(int is) {return QP_inj[is];}

double Collective::getPotWell_depth() {return PW_depth;}
double Collective::getPotWell_rmin() {return PW_rmin;}
double Collective::getPotWell_rmax() {return PW_rmax;}

int Collective::getNumPotGrids() {return NumPotGrids;}
double Collective::getPotGridRadius(int g) {return PotGridRadius[g];}
double Collective::getPotGridProbDel(int g) { return PotGridProbDel[g];}
double Collective::getPotGridPot(int g) { return PotGridPot[g];}
double Collective::getLangdonCorrection(){return LangdonCorrection;}
int Collective::getPoissonFreq(){return PoissonFreq;}
double Collective::getPoissonMArho() { return PoissonMArho;}
double Collective::getPoissonMAdiv() { return PoissonMAdiv;}
double Collective::getPoissonMAres() { return PoissonMAres;}
bool Collective::getChargeConserving(){return ChargeConserving;}
string Collective::getGaussCorrection() { return GaussCorrection; }
double Collective::getGaussEpsilon() { return GaussEpsilon; }
double Collective::getGaussGamma() { return GaussGamma; }
double Collective::getGaussMaxShift() { return GaussMaxShift; }
int Collective::getGaussDiagnostic() { return GaussDiagnostic; }
bool Collective::getSymmetricParticles(){return SymmetricParticles;}
string Collective::getRemoveDivE() { return RemoveDivE; }
bool Collective::getCurlCurl() { return CurlCurl; }
bool Collective::getExactMM() { return ExactMM; }
bool Collective::getAddExternalCurlB() { return AddExternalCurlB; }
bool Collective::getAddExternalCurlE() { return AddExternalCurlE; }
bool Collective::getEnergyConservingSmoothing() { return EnergyConservingSmoothing; }
bool Collective::getRelativistic() { return Relativistic; }
string Collective::getRelativisticPusher() { return RelativisticPusher; }
int Collective::getDistrSpec(int i) {return distr_spec[i];}
double Collective::getK_Kappa(int i) {return k_kappa[i];}

bool Collective::getSecondInjector() { 
  if (secondInjector == "yes") return true;
  else return false;
}
