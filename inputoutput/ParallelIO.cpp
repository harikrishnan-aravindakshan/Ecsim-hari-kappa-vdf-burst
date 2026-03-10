
#include <fstream>
#include <vector>
#include <limits>
#include <cmath>
#include <algorithm>
#include <sstream>

#include "ParallelIO.h"
#include "MPIdata.h"

#ifdef USEH5HUT
#include <hdf5.h>

namespace {

hid_t VDF_OpenOrCreateGroup(hid_t parent, const std::string &name) {
  if (H5Lexists(parent, name.c_str(), H5P_DEFAULT) > 0) {
    return H5Gopen2(parent, name.c_str(), H5P_DEFAULT);
  }
  return H5Gcreate2(parent, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
}

bool VDF_WriteDataset1D(hid_t group, const std::string &name, const double *data, hsize_t n) {
  if (H5Lexists(group, name.c_str(), H5P_DEFAULT) > 0) {
    H5Ldelete(group, name.c_str(), H5P_DEFAULT);
  }
  hsize_t dims[1] = { n };
  hid_t space = H5Screate_simple(1, dims, NULL);
  if (space < 0) return false;
  hid_t dset = H5Dcreate2(group, name.c_str(), H5T_NATIVE_DOUBLE, space,
                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (dset < 0) { H5Sclose(space); return false; }
  H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
  H5Dclose(dset);
  H5Sclose(space);
  return true;
}

bool VDF_WriteDataset2D(hid_t group, const std::string &name, const double *data,
                        hsize_t nx, hsize_t ny) {
  if (H5Lexists(group, name.c_str(), H5P_DEFAULT) > 0) {
    H5Ldelete(group, name.c_str(), H5P_DEFAULT);
  }
  hsize_t dims[2] = { nx, ny };
  hid_t space = H5Screate_simple(2, dims, NULL);
  if (space < 0) return false;
  hid_t dset = H5Dcreate2(group, name.c_str(), H5T_NATIVE_DOUBLE, space,
                          H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (dset < 0) { H5Sclose(space); return false; }
  H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
  H5Dclose(dset);
  H5Sclose(space);
  return true;
}

bool VDF_WriteIntAttribute(hid_t obj, const std::string &name, int value) {
  if (H5Aexists(obj, name.c_str()) > 0) H5Adelete(obj, name.c_str());
  hid_t space = H5Screate(H5S_SCALAR);
  if (space < 0) return false;
  hid_t attr = H5Acreate2(obj, name.c_str(), H5T_NATIVE_INT, space,
                          H5P_DEFAULT, H5P_DEFAULT);
  if (attr < 0) { H5Sclose(space); return false; }
  H5Awrite(attr, H5T_NATIVE_INT, &value);
  H5Aclose(attr);
  H5Sclose(space);
  return true;
}

bool VDF_WriteDoubleAttribute(hid_t obj, const std::string &name, double value) {
  if (H5Aexists(obj, name.c_str()) > 0) H5Adelete(obj, name.c_str());
  hid_t space = H5Screate(H5S_SCALAR);
  if (space < 0) return false;
  hid_t attr = H5Acreate2(obj, name.c_str(), H5T_NATIVE_DOUBLE, space,
                          H5P_DEFAULT, H5P_DEFAULT);
  if (attr < 0) { H5Sclose(space); return false; }
  H5Awrite(attr, H5T_NATIVE_DOUBLE, &value);
  H5Aclose(attr);
  H5Sclose(space);
  return true;
}

}  // anonymous namespace
#endif

/*! Function used to write the EM fields using the parallel HDF5 library */
void WriteOutputParallel(Grid3DCU *grid, EMfields3D *EMf, Particles3Dcomm *part, Collective *col, VCtopology3D *vct, int cycle){

#ifdef PHDF5
  string       grpname;
  string       dtaname;

  stringstream filenmbr;
  string       filename;

  bool         bp;

  /* ------------------- */
  /* Setup the file name */
  /* ------------------- */

  filenmbr << setfill('0') << setw(5) << cycle;
  filename = col->getSaveDirName() + "/" + col->getSimName() + "_" + filenmbr.str() + ".h5";

  /* ---------------------------------------------------------------------------- */
  /* Define the number of cells in the globa and local mesh and set the mesh size */
  /* ---------------------------------------------------------------------------- */

  int nxc = grid->getNXC();
  int nyc = grid->getNYC();
  int nzc = grid->getNZC();

  int    dglob[3] = { col ->getNxc()  , col ->getNyc()  , col ->getNzc()   };
  int    dlocl[3] = { nxc-2,            nyc-2,            nzc-2 };
  double L    [3] = { col ->getLx ()  , col ->getLy ()  , col ->getLz ()   };

  /* --------------------------------------- */
  /* Declare and open the parallel HDF5 file */
  /* --------------------------------------- */

  PHDF5fileClass outputfile(filename, 3, vct->getCoordinates(), vct->getComm());

  bp = false;
  if (col->getParticlesOutputCycle() > 0) bp = true;

  outputfile.CreatePHDF5file(L, dglob, dlocl, bp);

  /* ------------------------ */
  /* Write the Electric field */
  /* ------------------------ */

  grpname = "Fields";
  dtaname = "Ex";
  outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getExc(grid), nxc-2, nyc-2, nzc-2);

  grpname = "Fields";
  dtaname = "Ey";
  outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getEyc(grid), nxc-2, nyc-2, nzc-2);

  grpname = "Fields";
  dtaname = "Ez";
  outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getEzc(grid), nxc-2, nyc-2, nzc-2);

  /* ------------------------ */
  /* Write the Magnetic field */
  /* ------------------------ */

  grpname = "Fields";
  dtaname = "Bx";
  outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getBxc(), nxc-2, nyc-2, nzc-2);

  grpname = "Fields";
  dtaname = "By";
  outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getByc(), nxc-2, nyc-2, nzc-2);

  grpname = "Fields";
  dtaname = "Bz";
  outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getBzc(), nxc-2, nyc-2, nzc-2);

  /* ----------------------------------------------- */
  /* Write the Charge Density field for each species */
  /* ----------------------------------------------- */

  for (int is = 0; is < col->getNs(); is++)
  {
    stringstream snmbr;
    snmbr << is;

    grpname = "Fields";
    dtaname = "Rho_" + snmbr.str();
    outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getRHOcs(grid, is), nxc-2, nyc-2, nzc-2);
  }

  /* ---------------------------------------- */
  /* Write the Current field for each species */
  /* ---------------------------------------- */

  for (int is = 0; is < col->getNs(); is++)
  {
    stringstream snmbr;
    snmbr << is;

    grpname = "Fields";
    dtaname = "Jx_" + snmbr.str();
    //outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getJxsc(grid, is), nxc-2, nyc-2, nzc-2);
    outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getJxs(is), nxn-2, nyn-2, nzn-2, is);

    grpname = "Fields";
    dtaname = "Jy_" + snmbr.str();
    //outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getJysc(grid, is), nxc-2, nyc-2, nzc-2);
    outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getJys(is), nxn-2, nyn-2, nzn-2, is);

    grpname = "Fields";
    dtaname = "Jz_" + snmbr.str();
    //outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getJzsc(grid, is), nxc-2, nyc-2, nzc-2);
    outputfile.WritePHDF5dataset(grpname, dtaname, EMf->getJzs(is), nxn-2, nyn-2, nzn-2, is);
  }

  outputfile.ClosePHDF5file();

#else  
  cout << " ERROR: The input file request the use of the Parallel HDF5 functions, but the code has been compiled using the sequential HDF5 library. " << endl;
  cout << "        Recompile the code using the parallel HDF5 options or change the input file options. " << endl;
  abort();
#endif

}

/*! Function to write the EM fields using the H5hut library. */
void WriteFieldsH5hut(int nspec, Grid3DCU *grid, EMfields3D *EMf, Collective *col, VCtopology3D *vct, int cycle){

#ifdef USEH5HUT

  H5output file;

  /* ---------------- */
  /* Write the fields */
  /* ---------------- */

  string filename = col->getSaveDirName() + "/" + col->getSimName();

  file.SetNameCycle(filename, cycle);

  file.OpenFieldsFile("Node", nspec, col->getNxc()+1, col->getNyc()+1, col->getNzc()+1, vct->getCoordinates(), vct->getDivisions(), vct->getComm());

  file.WriteFields(EMf->getEx(),    "Ex",    grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getEy(),    "Ey",    grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getEz(),    "Ez",    grid->getNXN(), grid->getNYN(), grid->getNZN());
  //file.WriteFields(EMf->getDivE(),  "divE",  grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getDivB(),  "divB",  grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getBx(),    "Bx",    grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getBy(),    "By",    grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getBz(),    "Bz",    grid->getNXN(), grid->getNYN(), grid->getNZN());
  //file.WriteFields(EMf->getBxTot(), "Btx",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  //file.WriteFields(EMf->getByTot(), "Bty",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  //file.WriteFields(EMf->getBzTot(), "Btz",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getBx_ext_io(), "Bx_ext",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getBy_ext_io(), "By_ext",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getBz_ext_io(), "Bz_ext",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getEx_ext(), "Ex_ext",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getEy_ext(), "Ey_ext",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getEz_ext(), "Ez_ext",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  file.WriteFields(EMf->getLambda(), "Lambda", grid->getNXN(), grid->getNYN(), grid->getNZN());
  //file.WriteFields(EMf->getRhoAverage(), "rho_avg",   grid->getNXN(), grid->getNYN(), grid->getNZN());
  
  for (int is=0; is<nspec; is++) {
    stringstream  ss;
    ss << is;
    string s_is = ss.str();
    file.WriteFields(EMf->getRHOns(is), "rho_"+ s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getNns(is),   "N_"  + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getJxs(is),   "Jx_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getJys(is),   "Jy_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getJzs(is),   "Jz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());

    file.WriteFields(EMf->getEFxs(is),   "EFx_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getEFys(is),   "EFy_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getEFzs(is),   "EFz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());

    if (col->getSaveHeatFluxTensor()) {
      file.WriteFields(EMf->getQxxxs(is),   "Qxxx_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQxxys(is),   "Qxxy_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQxyys(is),   "Qxyy_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQxzzs(is),   "Qxzz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQyyys(is),   "Qyyy_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQyzzs(is),   "Qyzz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQzzzs(is),   "Qzzz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQxyzs(is),   "Qxyz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQxxzs(is),   "Qxxz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
      file.WriteFields(EMf->getQyyzs(is),   "Qyyz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    }

    file.WriteFields(EMf->getPxx(is),   "Pxx_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getPxy(is),   "Pxy_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getPxz(is),   "Pxz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getPyy(is),   "Pyy_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getPyz(is),   "Pyz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    file.WriteFields(EMf->getPzz(is),   "Pzz_" + s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());

    // Charge removed: interpolation from cells to nodes:
    grid->interpC2N(EMf->getTmpX(), EMf->getQrem(is));
    communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getTmpX(), 0, 0, 0, 0, 0, 0, vct);
    file.WriteFields(EMf->getTmpX(), "Qrem_" + s_is,   grid->getNXN(), grid->getNYN(), grid->getNZN());
  }

  file.CloseFieldsFile();

//--- SAVE FIELDS IN THE CELLS:
  file.OpenFieldsFile("Cell", nspec, col->getNxc(), col->getNyc(), col->getNzc(), vct->getCoordinates(), vct->getDivisions(), vct->getComm());
  file.WriteFields(EMf->getBxc(), "Bxc", grid->getNXC(), grid->getNYC(), grid->getNZC());
  file.WriteFields(EMf->getByc(), "Byc", grid->getNXC(), grid->getNYC(), grid->getNZC());
  file.WriteFields(EMf->getBzc(), "Bzc", grid->getNXC(), grid->getNYC(), grid->getNZC());
  file.WriteFields(EMf->getDivE(),  "divE",  grid->getNXC(), grid->getNYC(), grid->getNZC());
  file.WriteFields(EMf->getDivAverage(), "divE_avg",   grid->getNXC(), grid->getNYC(), grid->getNZC());
  file.WriteFields(EMf->getRHOc_avg(), "rhoc_avg",   grid->getNXC(), grid->getNYC(), grid->getNZC());
  file.WriteFields(EMf->getLambdaC(), "LambdaC", grid->getNXC(), grid->getNYC(), grid->getNZC());
  for (int is = 0; is < nspec; is++){
            std::stringstream  ss;
            ss << is;
            std::string s_is = ss.str();
            file.WriteFields(EMf->getRHOc_avg_sp(is), "rhoc_avg_sp_"+s_is, grid->getNXC(), grid->getNYC(), grid->getNZC());
        }

  file.CloseFieldsFile();
//--- END SAVE FIELDS IN THE CELLS.

#else  
  cout << " ERROR: The input file request the use of the H5hut library, but the code has been compiled using other method. " << endl;
  cout << "        Recompile the code using the H5hut options or change the input file. " << endl;
  abort();
#endif

}

/*! Function to write the particles using the H5hut library. */
void WritePartclH5hut(int nspec, Grid3DCU *grid, Particles3Dcomm *part, Collective *col, VCtopology3D *vct, int cycle, bool test){

#ifdef USEH5HUT

  H5output file;

  string subfolder = "";
  if (test) subfolder = "_Test";

  string filename = col->getSaveDirName() + "/" + col->getSimName() + subfolder;

  file.SetNameCycle(filename, cycle);

  /* ------------------- */
  /* Write the particles */
  /* ------------------- */

  file.OpenPartclFile(nspec, vct->getComm());
	if (test) {
    for (int i=0; i<nspec; i++){
        file.WriteTestParticles(i, part[i].getNOP(),
                               part[i].getParticleRankall(), 
                               part[i].getParticleIDall(), 
                               part[i].getQall(),
                               part[i].getXall(),
                               part[i].getYall(),
                               part[i].getZall(),
                               part[i].getUall(),
                               part[i].getVall(),
                               part[i].getWall(),
                               part[i].getExall(),
                               part[i].getEyall(),
                               part[i].getEzall(),
                               part[i].getBxall(),
                               part[i].getByall(),
                               part[i].getBzall(),
                               vct->getComm());
    }
  } else {
    for (int i=0; i<nspec; i++){
      if (col->getTrackParticleID(i)) {
        file.WriteParticles(i, part[i].getNOP(),
                               part[i].getParticleRankall(), 
                               part[i].getParticleIDall(), 
                               part[i].getQall(),
                               part[i].getXall(),
                               part[i].getYall(),
                               part[i].getZall(),
                               part[i].getUall(),
                               part[i].getVall(),
                               part[i].getWall(),
                               vct->getComm());
      } else {
        file.WriteParticles(i, part[i].getNOP(),
                               part[i].getQall(),
                               part[i].getXall(),
                               part[i].getYall(),
                               part[i].getZall(),
                               part[i].getUall(),
                               part[i].getVall(),
                               part[i].getWall(),
                               vct->getComm());
      }
    }
  }
  file.ClosePartclFile();

#else  
  cout << " ERROR: The input file request the use of the H5hut library, but the code has been compiled using other method. " << endl;
  cout << "        Recompile the code using the H5hut options or change the input file. " << endl;
  abort();
#endif

}

/*! Function to write the particles using the H5hut library. */
void WriteDownsamplePartclH5hut(int nspec, Grid3DCU *grid, Particles3Dcomm *part, Collective *col, VCtopology3D *vct, int cycle, bool test){

#ifdef USEH5HUT

  H5output file;

  string subfolder = "";
  subfolder = "_Dsample";

  string filename = col->getSaveDirName() + "/" + col->getSimName() + subfolder;

  file.SetNameCycle(filename, cycle);

  /* ------------------- */
  /* Write the particles */
  /* ------------------- */

  file.OpenPartclFile(nspec, vct->getComm());
  for (int i=0; i<nspec; i++) {
    long long npd = part[i].getNOPd();
    file.WriteParticles(i, npd,
                           part[i].getQd(npd),
                           part[i].getXd(npd),
                           part[i].getYd(npd),
                           part[i].getZd(npd),
                           part[i].getUd(npd),
                           part[i].getVd(npd),
                           part[i].getWd(npd),
                           vct->getComm());
  }
  file.ClosePartclFile();

#else  
  cout << " ERROR: The input file request the use of the H5hut library, but the code has been compiled using other method. " << endl;
  cout << "        Recompile the code using the H5hut options or change the input file. " << endl;
  abort();
#endif
}

void ReadPartclH5hut(int nspec, Particles3Dcomm *part, Collective *col, VCtopology3D *vct, Grid3DCU *grid){
#ifdef USEH5HUT

  H5input infile;
  double L[3] = {col->getLx(), col->getLy(), col->getLz()};

  infile.SetNameCycle(col->getinitfile(), col->getLast_cycle());
  infile.OpenPartclFile(nspec, vct->getCartesian_rank(), vct->getNproc(), vct->getComm());

  for (int s = 0; s < nspec; s++){

    infile.ReadParticles(vct->getCartesian_rank(),
                         vct->getNproc(),      s, 
                         vct->getDivisions(),  L,
                         vct->getComm());

    part[s].allocate(false, s, infile.get_nops(), col, vct, grid);

    infile.LoadParticles(infile.get_nops(), vct->getCartesian_rank(),
                         vct->getNproc(),      s,
                         vct->getDivisions(),  L,
                         vct->getComm(),
                         part[s].getQall(),
                         part[s].getXall(),
                         part[s].getYall(),
                         part[s].getZall(),
                         part[s].getUall(),
                         part[s].getVall(),
                         part[s].getWall());

  }
  infile.ClosePartclFile();

//--- TEST PARTICLE LECTURE:
//  for (int s = 0; s < nspec; s++){
//    for (int n = 0; n < part[s].getNOP(); n++){
//      double ix = part[s].getX(n);
//      double iy = part[s].getY(n);
//      double iz = part[s].getZ(n);
//      if (ix<=0 || iy<=0 || iz <=0) {
//        cout << " ERROR: This particle has negative position. " << endl;
//        cout << "        n = " << n << "/" << part[s].getNOP();
//        cout << "       ix = " << ix;
//        cout << "       iy = " << iy;
//        cout << "       iz = " << iz;
//      }
//    }
//  }
//--- END TEST

#endif
}

int ReadFieldsH5hut(int nspec, bool readext, bool readBc, EMfields3D *EMf, Collective *col, VCtopology3D *vct, Grid3DCU *grid){
#ifdef USEH5HUT

  H5input infile;

  infile.SetNameCycle(col->getinitfile(), col->getLast_cycle());

  infile.OpenFieldsFile("Node", nspec, col->getNxc()+1,
                                       col->getNyc()+1,
                                       col->getNzc()+1,
                                       vct->getCoordinates(),
                                       vct->getDivisions(),
                                       vct->getComm());

  infile.ReadFields(EMf->getEx(), "Ex", grid->getNXN(), grid->getNYN(), grid->getNZN());
  infile.ReadFields(EMf->getEy(), "Ey", grid->getNXN(), grid->getNYN(), grid->getNZN());
  infile.ReadFields(EMf->getEz(), "Ez", grid->getNXN(), grid->getNYN(), grid->getNZN());
  infile.ReadFields(EMf->getBx(), "Bx", grid->getNXN(), grid->getNYN(), grid->getNZN());
  infile.ReadFields(EMf->getBy(), "By", grid->getNXN(), grid->getNYN(), grid->getNZN());
  infile.ReadFields(EMf->getBz(), "Bz", grid->getNXN(), grid->getNYN(), grid->getNZN());


  //if (col->getPoissonCorrection() == "yes") {
  //  infile.ReadFields(EMf->getRhoAverage(), "rho_avg", grid->getNXN(), grid->getNYN(), grid->getNZN());
  //}

  for (int is = 0; is < nspec; is++){
    std::stringstream  ss;
    ss << is;
    std::string s_is = ss.str();
    infile.ReadFields(EMf->getRHOns(is), "rho_"+s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getJxs(is), "Jx_"+s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getJys(is), "Jy_"+s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getJzs(is), "Jz_"+s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getPxx(is), "Pxx_"+s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getPyy(is), "Pyy_"+s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getPzz(is), "Pzz_"+s_is, grid->getNXN(), grid->getNYN(), grid->getNZN());
  }

  // Comm ghost nodes for B-field
  communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx(), col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy(), col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz(), col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

  // communicate E
  communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEx(), col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
  communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEy(), col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
  communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEz(), col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  int err_Lambda = infile.ReadFields(EMf->getLambda(), "Lambda", grid->getNXN(), grid->getNYN(), grid->getNZN());
  	if (err_Lambda == 0){
  		communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getLambda(), col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  	}
  	else {
  	    int rank;
  	    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  	    if (rank == 0) {
  	      fprintf(stderr,"\n"
  	                     "=======================================================================\n"
  	                     " WARNING: Lambda has not been found in the restart file. \n"
  	                     "=======================================================================\n"
  	           );
  	    }
  	}

  if (readext) {

    infile.ReadFields(EMf->getBx_ext(), "Bx_ext", grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getBy_ext(), "By_ext", grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getBz_ext(), "Bz_ext", grid->getNXN(), grid->getNYN(), grid->getNZN());
     communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBx_ext(), col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
     communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBy_ext(), col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
     communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getBz_ext(), col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);

    grid->interpN2C(EMf->getBxc_ext(), EMf->getBx_ext());
    grid->interpN2C(EMf->getByc_ext(), EMf->getBy_ext());
    grid->interpN2C(EMf->getBzc_ext(), EMf->getBz_ext());
    infile.ReadFields(EMf->getEx_ext(), "Ex_ext", grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getEy_ext(), "Ey_ext", grid->getNXN(), grid->getNYN(), grid->getNZN());
    infile.ReadFields(EMf->getEz_ext(), "Ez_ext", grid->getNXN(), grid->getNYN(), grid->getNZN());
    communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEx_ext(), col->bcEx[0],col->bcEx[1],col->bcEx[2],col->bcEx[3],col->bcEx[4],col->bcEx[5], vct);
      communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEy_ext(), col->bcEy[0],col->bcEy[1],col->bcEy[2],col->bcEy[3],col->bcEy[4],col->bcEy[5], vct);
      communicateNodeBC(grid->getNXN(), grid->getNYN(), grid->getNZN(), EMf->getEz_ext(), col->bcEz[0],col->bcEz[1],col->bcEz[2],col->bcEz[3],col->bcEz[4],col->bcEz[5], vct);

  }

  double*** Exth = EMf->getExth();
  double*** Eyth = EMf->getEyth();
  double*** Ezth = EMf->getEzth();
  double*** Ex = EMf->getEx();
  double*** Ey = EMf->getEy();
  double*** Ez = EMf->getEz();
  for (int i=0; i<grid->getNXN(); i++) 
    for (int j=0; j<grid->getNYN(); j++) 
      for (int k=0; k<grid->getNZN(); k++) {
        Exth[i][j][k] = Ex[i][j][k];
        Eyth[i][j][k] = Ey[i][j][k];
        Ezth[i][j][k] = Ez[i][j][k];
      }

  for (int is = 0; is < nspec; is++)
    grid->interpN2C(EMf->getRHOcs(), is, EMf->getRHOns());

  infile.CloseFieldsFile();

    //---READ FROM THE CELLS:
  int err = infile.OpenFieldsFile("Cell", nspec, col->getNxc(),
                                  col->getNyc(),
                                  col->getNzc(),
                                  vct->getCoordinates(),
                                  vct->getDivisions(),
                                  vct->getComm());

  if (err == 0) {
    infile.ReadFields(EMf->getBxc(), "Bxc", grid->getNXC(), grid->getNYC(), grid->getNZC());
    infile.ReadFields(EMf->getByc(), "Byc", grid->getNXC(), grid->getNYC(), grid->getNZC());
    infile.ReadFields(EMf->getBzc(), "Bzc", grid->getNXC(), grid->getNYC(), grid->getNZC());
    infile.ReadFields(EMf->getLambdaC(), "LambdaC", grid->getNXC(), grid->getNYC(), grid->getNZC());
    infile.ReadFields(EMf->getRHOc_avg(), "rhoc_avg",   grid->getNXC(), grid->getNYC(), grid->getNZC());

    //if (col->getPoissonCorrection() == "yes") {
      infile.ReadFields(EMf->getDivAverage(), "divE_avg", grid->getNXC(), grid->getNYC(), grid->getNZC());
    //}
      for (int is = 0; is < nspec; is++){
          std::stringstream  ss;
          ss << is;
          std::string s_is = ss.str();
          infile.ReadFields(EMf->getRHOc_avg_sp(is), "rhoc_avg_sp_"+s_is, grid->getNXC(), grid->getNYC(), grid->getNZC());
      }
    infile.CloseFieldsFile();
    //---END READ FROM THE CELLS
  } else {
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (rank == 0) {
      fprintf(stderr,"\n"
                     "=======================================================================\n"
                     " WARNING: Field file on the cells has not been found. The value on the \n"
                     " cells will be computed by interpolation from the nodes\n" 
                     "=======================================================================\n"
           );
    }
    grid->interpN2C(EMf->getBxc(), EMf->getBx());
    grid->interpN2C(EMf->getByc(), EMf->getBy());
    grid->interpN2C(EMf->getBzc(), EMf->getBz());
    grid->interpN2C(EMf->getLambdaC(), EMf->getLambda());
  }

  communicateCenterBC(grid->getNXC(), grid->getNYC(), grid->getNZC(), EMf->getBxc(), col->bcBx[0],col->bcBx[1],col->bcBx[2],col->bcBx[3],col->bcBx[4],col->bcBx[5], vct);
  communicateCenterBC(grid->getNXC(), grid->getNYC(), grid->getNZC(), EMf->getByc(), col->bcBy[0],col->bcBy[1],col->bcBy[2],col->bcBy[3],col->bcBy[4],col->bcBy[5], vct);
  communicateCenterBC(grid->getNXC(), grid->getNYC(), grid->getNZC(), EMf->getBzc(), col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);
  communicateCenterBC(grid->getNXC(), grid->getNYC(), grid->getNZC(), EMf->getLambdaC(), col->bcBz[0],col->bcBz[1],col->bcBz[2],col->bcBz[3],col->bcBz[4],col->bcBz[5], vct);


  return err_Lambda;
#endif

}

/*! Write velocity distribution functions (1D + 2D marginals) to a dedicated HDF5 file. */
void WriteVDFH5hut(int nspec, Particles3Dcomm *part, Collective *col, VCtopology3D *vct, int cycle) {
#ifdef USEH5HUT
  MPI_Comm comm = vct->getComm();
  int rank;
  MPI_Comm_rank(comm, &rank);

  int nbins = col->getDistNbins();
  if (nbins < 2) nbins = 50;

  // Build filename: <SaveDir>/<SimName>-VDF_CCCCCC.h5
  std::stringstream filenmbr;
  filenmbr << std::setfill('0') << std::setw(6) << cycle;
  std::string filename = col->getSaveDirName() + "/" + col->getSimName()
                        + "-VDF_" + filenmbr.str() + ".h5";

  for (int is = 0; is < nspec; is++) {
    long long nop = part[is].getNOP();
    long long global_nop = 0;
    MPI_Allreduce(&nop, &global_nop, 1, MPI_LONG_LONG, MPI_SUM, comm);
    if (global_nop == 0) continue;

    const double *u = part[is].getUall();
    const double *v = part[is].getVall();
    const double *w = part[is].getWall();
    const double *q = part[is].getQall();

    // --- Percentile-based auto-range ---
    // Each rank collects a subsample of velocities for percentile estimation
    const int maxSample = 10000;
    int localSample = (nop < maxSample) ? (int)nop : maxSample;
    int step = (nop > 0) ? (int)(nop / localSample) : 1;
    if (step < 1) step = 1;

    std::vector<double> sample_u, sample_v, sample_w;
    sample_u.reserve(localSample);
    sample_v.reserve(localSample);
    sample_w.reserve(localSample);
    for (long long i = 0; i < nop; i += step) {
      sample_u.push_back(u[i]);
      sample_v.push_back(v[i]);
      sample_w.push_back(w[i]);
    }

    // Gather all samples on all ranks for percentile computation
    int localCount = (int)sample_u.size();
    int totalCount = 0;
    MPI_Allreduce(&localCount, &totalCount, 1, MPI_INT, MPI_SUM, comm);

    // Gather counts from all ranks
    int nprocs;
    MPI_Comm_size(comm, &nprocs);
    std::vector<int> recvCounts(nprocs), displs(nprocs);
    MPI_Allgather(&localCount, 1, MPI_INT, recvCounts.data(), 1, MPI_INT, comm);
    displs[0] = 0;
    for (int p = 1; p < nprocs; p++)
      displs[p] = displs[p-1] + recvCounts[p-1];

    std::vector<double> all_u(totalCount), all_v(totalCount), all_w(totalCount);
    MPI_Allgatherv(sample_u.data(), localCount, MPI_DOUBLE,
                   all_u.data(), recvCounts.data(), displs.data(), MPI_DOUBLE, comm);
    MPI_Allgatherv(sample_v.data(), localCount, MPI_DOUBLE,
                   all_v.data(), recvCounts.data(), displs.data(), MPI_DOUBLE, comm);
    MPI_Allgatherv(sample_w.data(), localCount, MPI_DOUBLE,
                   all_w.data(), recvCounts.data(), displs.data(), MPI_DOUBLE, comm);

    // Sort and find 0.5th and 99.5th percentile
    std::sort(all_u.begin(), all_u.end());
    std::sort(all_v.begin(), all_v.end());
    std::sort(all_w.begin(), all_w.end());

    int lo = (int)(0.005 * totalCount);
    int hi = (int)(0.995 * totalCount);
    if (lo < 0) lo = 0;
    if (hi >= totalCount) hi = totalCount - 1;
    if (lo >= hi) { lo = 0; hi = totalCount - 1; }

    double vmin_u = all_u[lo], vmax_u = all_u[hi];
    double vmin_v = all_v[lo], vmax_v = all_v[hi];
    double vmin_w = all_w[lo], vmax_w = all_w[hi];

    // Ensure non-zero range
    auto ensureRange = [](double &mn, double &mx) {
      if (!(mx - mn > 0.0)) {
        double c = mn;
        double s = (std::fabs(c) > 0.0) ? std::fabs(c) * 1e-3 : 1.0;
        mn = c - 0.5 * s;
        mx = c + 0.5 * s;
      }
    };
    ensureRange(vmin_u, vmax_u);
    ensureRange(vmin_v, vmax_v);
    ensureRange(vmin_w, vmax_w);

    double dvx = (vmax_u - vmin_u) / (double)nbins;
    double dvy = (vmax_v - vmin_v) / (double)nbins;
    double dvz = (vmax_w - vmin_w) / (double)nbins;

    // Build edges
    std::vector<double> vx_edges(nbins + 1), vy_edges(nbins + 1), vz_edges(nbins + 1);
    for (int i = 0; i <= nbins; i++) {
      vx_edges[i] = vmin_u + dvx * (double)i;
      vy_edges[i] = vmin_v + dvy * (double)i;
      vz_edges[i] = vmin_w + dvz * (double)i;
    }

    // --- Local binning: 1D and 2D marginals ---
    std::vector<double> f_vx(nbins, 0.0), f_vy(nbins, 0.0), f_vz(nbins, 0.0);
    std::vector<double> f_vxvy(nbins * nbins, 0.0);
    std::vector<double> f_vxvz(nbins * nbins, 0.0);
    std::vector<double> f_vyvz(nbins * nbins, 0.0);

    for (long long i = 0; i < nop; i++) {
      double weight = std::fabs(q[i]);
      int ix = (int)std::floor((u[i] - vmin_u) / dvx);
      int iy = (int)std::floor((v[i] - vmin_v) / dvy);
      int iz = (int)std::floor((w[i] - vmin_w) / dvz);
      if (ix < 0) ix = 0; else if (ix >= nbins) ix = nbins - 1;
      if (iy < 0) iy = 0; else if (iy >= nbins) iy = nbins - 1;
      if (iz < 0) iz = 0; else if (iz >= nbins) iz = nbins - 1;

      f_vx[ix] += weight;
      f_vy[iy] += weight;
      f_vz[iz] += weight;
      f_vxvy[ix * nbins + iy] += weight;
      f_vxvz[ix * nbins + iz] += weight;
      f_vyvz[iy * nbins + iz] += weight;
    }

    // --- MPI reduce all histograms ---
    MPI_Allreduce(MPI_IN_PLACE, f_vx.data(), nbins, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, f_vy.data(), nbins, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, f_vz.data(), nbins, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, f_vxvy.data(), nbins * nbins, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, f_vxvz.data(), nbins * nbins, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, f_vyvz.data(), nbins * nbins, MPI_DOUBLE, MPI_SUM, comm);

    // --- Normalize to PDF ---
    double total_weight = 0.0;
    for (int i = 0; i < nbins; i++) total_weight += f_vx[i];

    if (total_weight > 0.0) {
      // 1D: integrate so that sum(f * dv) = 1
      for (int i = 0; i < nbins; i++) { f_vx[i] /= (total_weight * dvx); }
      for (int i = 0; i < nbins; i++) { f_vy[i] /= (total_weight * dvy); }
      for (int i = 0; i < nbins; i++) { f_vz[i] /= (total_weight * dvz); }
      // 2D: integrate so that sum(f * dvA * dvB) = 1
      double norm_xy = total_weight * dvx * dvy;
      double norm_xz = total_weight * dvx * dvz;
      double norm_yz = total_weight * dvy * dvz;
      for (int i = 0; i < nbins * nbins; i++) { f_vxvy[i] /= norm_xy; }
      for (int i = 0; i < nbins * nbins; i++) { f_vxvz[i] /= norm_xz; }
      for (int i = 0; i < nbins * nbins; i++) { f_vyvz[i] /= norm_yz; }
    }

    // --- Rank 0 writes to HDF5 ---
    if (rank == 0) {
      hid_t file_id;
      // Open or create the VDF file
      if (is == 0) {
        file_id = H5Fcreate(filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      } else {
        file_id = H5Fopen(filename.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
      }
      if (file_id < 0) {
        std::cout << " WARNING: Could not open VDF file: " << filename << std::endl;
        continue;
      }

      std::stringstream sstm;
      sstm << "species_" << is;
      hid_t sp_group = VDF_OpenOrCreateGroup(file_id, sstm.str());

      if (sp_group >= 0) {
        VDF_WriteDataset1D(sp_group, "vx_edges", vx_edges.data(), nbins + 1);
        VDF_WriteDataset1D(sp_group, "vy_edges", vy_edges.data(), nbins + 1);
        VDF_WriteDataset1D(sp_group, "vz_edges", vz_edges.data(), nbins + 1);

        VDF_WriteDataset1D(sp_group, "f_vx", f_vx.data(), nbins);
        VDF_WriteDataset1D(sp_group, "f_vy", f_vy.data(), nbins);
        VDF_WriteDataset1D(sp_group, "f_vz", f_vz.data(), nbins);

        VDF_WriteDataset2D(sp_group, "f_vxvy", f_vxvy.data(), nbins, nbins);
        VDF_WriteDataset2D(sp_group, "f_vxvz", f_vxvz.data(), nbins, nbins);
        VDF_WriteDataset2D(sp_group, "f_vyvz", f_vyvz.data(), nbins, nbins);

        VDF_WriteIntAttribute(sp_group, "nbins", nbins);
        VDF_WriteDoubleAttribute(sp_group, "vmin_x", vmin_u);
        VDF_WriteDoubleAttribute(sp_group, "vmax_x", vmax_u);
        VDF_WriteDoubleAttribute(sp_group, "vmin_y", vmin_v);
        VDF_WriteDoubleAttribute(sp_group, "vmax_y", vmax_v);
        VDF_WriteDoubleAttribute(sp_group, "vmin_z", vmin_w);
        VDF_WriteDoubleAttribute(sp_group, "vmax_z", vmax_w);
        VDF_WriteDoubleAttribute(sp_group, "total_weight", total_weight);

        H5Gclose(sp_group);
      }

      H5Fclose(file_id);
    }
  }

#else
  // No H5hut support
  std::cout << " WARNING: VDF output requested but code compiled without USEH5HUT." << std::endl;
#endif
}
