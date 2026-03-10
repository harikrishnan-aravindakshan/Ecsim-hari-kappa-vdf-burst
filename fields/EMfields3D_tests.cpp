#include "EMfields3D.h"

/*! Test of the curl in cylindrical coordinates */
void EMfields3D::testCurl(Grid* grid, int mode)
{
  static char sitio[256];
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  double A = 2*M_PI/Lx;
  double B = 2*M_PI/Ly;
  double errR = 0;
  double errZ = 0;
  double errP = 0;

  if (mode == 0) {
    if (rank == 0) fprintf(stderr,"# Test Curl Nodes -> Centers\n");
    sprintf(sitio,"testCurl_N2C_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    for (int i=0; i<nxn; i++)
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          Ex[i][j][k] = cos(A*r)*cos(B*z);
          Ey[i][j][k] = cos(A*r)*cos(B*z);
          Ez[i][j][k] = r*cos(A*r)*cos(B*z);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e\n", r,z,p,Ex[i][j][k],Ey[i][j][k],Ez[i][j][k]);
          if (Cylindrical) Ez[i][j][k] *= -1; // z = - theta
        } 

    fprintf(fd,"\n\n\n\n");

    if (Cylindrical) grid->curlN2C_cyl(Bxc, Byc, Bzc, Ex, Ey, Ez);
    else  grid->curlN2C(Bxc, Byc, Bzc, Ex, Ey, Ez);

    int ntc = (nxc-2)*(nyc-2)*(nzc-2);
    for (int i=1; i<nxc-1; i++)
      for (int j=1; j<nyc-1; j++) 
        for (int k=1; k<nzc-1; k++) {

           double cR,cZ,cP;
           double r = grid->getXC(i,j,k);
           double z = grid->getYC(i,j,k);
           double p = grid->getZC(i,j,k);
          if (Cylindrical) {
            cR = B*r*cos(A*r)*sin(B*z);
            cZ = cos(B*z)*(2*cos(A*r) - A*r*sin(A*r));
            cP = B*cos(A*r)*sin(B*z) - A*sin(A*r)*cos(B*z);
          } else {
            cR = -B*r*cos(r*A)*sin(z*B);
            cZ = -(cos(r*A) - A*r*sin(A*r))*cos(B*z);
            cP =  B*cos(A*r)*sin(B*z) - A*sin(A*r)*cos(B*z);
          }

          double nR = Bxc[i][j][k];
          double nZ = Byc[i][j][k];
          double nP = Bzc[i][j][k];

          double eR = fabs(cR - nR);
          double eZ = fabs(cZ - nZ);
          double eP = fabs(cP - nP);
          errR += eR;
          errZ += eZ;
          errP += eP;
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e\n"
                    , r, z, p, nR, nZ, nP, cR, cZ, cP, eR, eZ, eP);
        } 
    errR /= ntc;
    errZ /= ntc;
    errP /= ntc;
    fclose(fd);
  } else {
    if (rank == 0) fprintf(stderr,"# Test Curl Centers -> Nodes\n");
    sprintf(sitio,"testCurl_C2N_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    for (int i=0; i<nxc; i++)
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          Bxc[i][j][k] = cos(A*r)*cos(B*z);
          Byc[i][j][k] = cos(A*r)*cos(B*z);
          Bzc[i][j][k] = r*cos(A*r)*cos(B*z);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e\n", r,z,p,Bxc[i][j][k],Byc[i][j][k],Bzc[i][j][k]);
          // z = - theta
          if (Cylindrical) Bzc[i][j][k] *= -1;
        } 

    fprintf(fd,"\n\n\n\n");

    if (Cylindrical) grid->curlC2N_cyl(Ex, Ey, Ez, Bxc, Byc, Bzc);
    else grid->curlC2N(Ex, Ey, Ez, Bxc, Byc, Bzc);

    int ntn = (nxn-4)*(nyn-2)*(nzn-2);
    for (int i=2; i<nxn-2; i++)
      for (int j=1; j<nyn-1; j++) 
        for (int k=1; k<nzn-1; k++) {
          double cR,cZ,cP;
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);

          if (Cylindrical) {
            cR = B*r*cos(A*r)*sin(B*z);
            cZ = cos(B*z)*(2*cos(A*r) - A*r*sin(A*r));
            cP = B*cos(A*r)*sin(B*z) - A*sin(A*r)*cos(B*z);
          } else {
            cR = -B*r*cos(r*A)*sin(z*B);
            cZ = -(cos(r*A) - A*r*sin(A*r))*cos(B*z);
            cP =  B*cos(A*r)*sin(B*z) - A*sin(A*r)*cos(B*z);
          }

          double eR = fabs(cR - Ex[i][j][k]);
          double eZ = fabs(cZ - Ey[i][j][k]);
          double eP = fabs(cP - Ez[i][j][k]);
          errR += eR;
          errZ += eZ;
          errP += eP;
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e\n"
                    , r,z,p,Ex[i][j][k],Ey[i][j][k],Ez[i][j][k], cR, cZ, cP, eR, eZ, eP);
        } 
    errR /= ntn;
    errZ /= ntn;
    errP /= ntn;
    fclose(fd);
  }
  double totalErrR, totalErrZ, totalErrP;
  MPI_Allreduce(&errR, &totalErrR, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errZ, &totalErrZ, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errP, &totalErrP, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0) fprintf(stderr,"%3d %3d  %13.6e %13.6e %13.6e  %13.6e \n"
                               ,nxc-2, nyc-2
                               , totalErrR, totalErrZ, totalErrP, (totalErrR+totalErrZ+totalErrP)/3);
}

/*! Test of the divergence in cylindrical coordinates */
void EMfields3D::testDivergence(Grid* grid, int mode)
{
  static char sitio[256];
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  double errRel = 0;
  double A = 2*M_PI/Lx;
  double B = 2*M_PI/Ly;
  double err = 0;

  if (mode == 0) {
    if (rank == 0) fprintf(stderr,"# Test Divergence Nodes -> Centers\n");
    sprintf(sitio,"testDivergence_N2C_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");
  
    for (int i=0; i<nxn; i++)
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          Ex[i][j][k] = r*cos(A*r)*cos(B*z);
          Ey[i][j][k] = cos(A*r)*cos(B*z);
          Ez[i][j][k] = 0;
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e\n", r,z,p,Ex[i][j][k],Ey[i][j][k],Ez[i][j][k]);
          if (Cylindrical) Ez[i][j][k] *= -1; // z = - theta
        } 
  
    fprintf(fd,"\n\n\n\n");
  
    if (Cylindrical) grid->divN2C_cyl(tempX, Ex, Ey, Ez);
    else grid->divN2C(tempX, Ex, Ey, Ez);
  
    int ntc = (nxc-2)*(nyc-2)*(nzc-2);
    for (int i=1; i<nxc-1; i++)
      for (int j=1; j<nyc-1; j++) 
        for (int k=1; k<nzc-1; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
  
          double ref;
          if (Cylindrical) {
            ref = cos(B*z)*(2*cos(A*r) - A*r*sin(A*r))
                  - B*cos(A*r)*sin(B*z);
          } else {
            ref = cos(B*z)*(cos(A*r) - A*r*sin(A*r)) - B*cos(A*r)*sin(B*z);
          }
          double val = tempX[i][j][k];
          double errl = fabs(ref-val);
  
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e \n", r,z,p, ref, val, errl);
  				err += errl;
        } 
    err /= ntc;
    fclose(fd);
  } else {
    if (rank == 0) fprintf(stderr,"# Test Divergence Centers -> Nodes\n");
    sprintf(sitio,"testDivergence_C2N_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");
  
    for (int i=0; i<nxc; i++)
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          Bxc[i][j][k] = r*cos(A*r)*cos(B*z);
          Byc[i][j][k] = cos(A*r)*cos(B*z);
          Bzc[i][j][k] = 0;
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e\n", r,z,p,Bxc[i][j][k],Byc[i][j][k],Bzc[i][j][k]);
          if (Cylindrical) Bzc[i][j][k] *= -1; // z = - theta
        } 
  
    fprintf(fd,"\n\n\n\n");
  
    if (Cylindrical) grid->divC2N_cyl(tempX, Bxc, Byc, Bzc);
    else grid->divC2N(tempX, Bxc, Byc, Bzc);
  
    int ntn = (nxn-2)*(nyn-2)*(nzn-2);
    for (int i=1; i<nxn-1; i++)
      for (int j=1; j<nyn-1; j++) 
        for (int k=1; k<nzn-1; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
  
          double ref;
          if (Cylindrical) {
            ref = cos(B*z)*(2*cos(A*r) - A*r*sin(A*r))
                  - B*cos(A*r)*sin(B*z);
          } else {
            ref = cos(B*z)*(cos(A*r) - A*r*sin(A*r)) - B*cos(A*r)*sin(B*z);
          }
          double val = tempX[i][j][k];
          double errl = fabs(ref-val);
  
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e \n", r,z,p, ref, val, errl);
  				err += errl;
        } 
    err /= ntn;
    fclose(fd);
  }

  double totalErr =0;
  MPI_Allreduce(&err, &totalErr, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0) fprintf(stderr,"%3d %3d  %13.6e \n",nxc-2, nyc-2, totalErr);
}

/*! Test of the gradient in cylindrical coordinates */
void EMfields3D::testGradient(Grid* grid, int mode)
{
  static char sitio[256];
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  double errRel = 0;
  double A = 2*M_PI/Lx;
  double B = 2*M_PI/Ly;
  double errR = 0;
  double errZ = 0;
  double errP = 0;

  if (mode == 0) {
    /*
    if (rank == 0) printf("Test Gradient Nodes -> Centers\n");
    sprintf(sitio,"testGradient_N2C_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    for (int i=0; i<nxn; i++)
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          tempX[i][j][k] = cos(A*r)*cos(B*z);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e\n", r,z,p,tempX[i][j][k]);
        } 

    fprintf(fd,"\n\n\n\n");

    if (Cylindrical) grid->gradN2C_cyl(Bxc, Byc, Bzc, tempX);
    else  grid->curlN2C(Bxc, Byc, Bzc, tempX);

    int ntc = (nxc-2)*(nyc-2)*(nzc-2);
    double errR = 0;
    double errZ = 0;
    double errP = 0;
    for (int i=1; i<nxc-1; i++)
      for (int j=1; j<nyc-1; j++) 
        for (int k=1; k<nzc-1; k++) {

          double cR,cZ,cP;
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          cR = -A*sin(r*A)*cos(z*B);
          cZ = -B*cos(r*A)*sin(z*B);
          cP = 0;

          double nR = Bxc[i][j][k];
          double nZ = Byc[i][j][k];
          double nP = Bzc[i][j][k];

          double eR = fabs(cR - nR);
          double eZ = fabs(cZ - nZ);
          double eP = fabs(cP - nP);
          errR += eR;
          errZ += eZ;
          errP += eP;
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e\n"
                    , r, z, p, nR, nZ, nP, cR, cZ, cP, eR, eZ, eP);
        } 
    errR /= ntc;
    errZ /= ntc;
    errP /= ntc;
    fprintf(stdout,"%3d %3d  %13.6e %13.6e %13.6e  %13.6e \n"
                  ,nxn-2, nyn-2, errR, errZ, errP, (errR+errZ+errP)/3);
    fclose(fd);
    errRel = sqrt(errR+errZ+errP)/ntc;
    */
    return;
  } else {
    if (rank == 0) fprintf(stderr,"# Test Gradient Centers -> Nodes\n");
    sprintf(sitio,"testGradient_C2N_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    for (int i=0; i<nxc; i++)
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          tempXC[i][j][k] = cos(A*r)*cos(B*z);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e\n", r,z,p,tempXC[i][j][k]);
        } 

    fprintf(fd,"\n\n\n\n");

    if (Cylindrical) grid->gradC2N_cyl(Ex, Ey, Ez, tempXC);
    else  grid->gradC2N(Ex, Ey, Ez, tempXC);

    int ntn = (nxn-2)*(nyn-2)*(nzn-2);
    for (int i=1; i<nxn-1; i++)
      for (int j=1; j<nyn-1; j++) 
        for (int k=1; k<nzn-1; k++) {

          double cR,cZ,cP;
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          cR = -A*sin(r*A)*cos(z*B);
          cZ = -B*cos(r*A)*sin(z*B);
          cP = 0;

          double nR = Ex[i][j][k];
          double nZ = Ey[i][j][k];
          double nP = Ez[i][j][k];

          double eR = fabs(cR - nR);
          double eZ = fabs(cZ - nZ);
          double eP = fabs(cP - nP);
          errR += eR;
          errZ += eZ;
          errP += eP;
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e  "
                                        "%13.6e  %13.6e  %13.6e\n"
                    , r, z, p, nR, nZ, nP, cR, cZ, cP, eR, eZ, eP);
        } 
    errR /= ntn;
    errZ /= ntn;
    errP /= ntn;
    fclose(fd);
  }
  double totalErrR, totalErrZ, totalErrP;
  MPI_Allreduce(&errR, &totalErrR, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errZ, &totalErrZ, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errP, &totalErrP, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0) fprintf(stderr,"%3d %3d  %13.6e %13.6e %13.6e  %13.6e \n"
                               ,nxc-2, nyc-2
                               , totalErrR, totalErrZ, totalErrP, (totalErrR+totalErrZ+totalErrP)/3);
}

/*! Test of div(curl(A)) = 0 */
void EMfields3D::testDivCurl(Grid* grid, VirtualTopology3D* vct, int mode)
{
  static char sitio[256];
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  double err = 0;
  double A = 2*M_PI/Lx;
  double B = 2*M_PI/Ly;

  if (mode == 0) {
    if (rank == 0) fprintf(stderr,"# Test div(curl(A)) = 0 (C -> C) :   ");

    sprintf(sitio,"testDivCurl_C2C_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    double val = 0;
    for (int i=0; i<nxc; i++)
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          tempXC[i][j][k] = sin(A*r)*cos(B*z);
          tempYC[i][j][k] = cos(A*r)*cos(B*z);
          tempZC[i][j][k] = sin(A*r)*cos(B*z);
          //tempZC[i][j][k] = (Cylindrical == 1 ? r*cos(A*r)*cos(B*z) : cos(A*r)*cos(B*z));
          val += fabs(tempXC[i][j][k]);
          val += fabs(tempYC[i][j][k]);
          val += fabs(tempZC[i][j][k]);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e \n"
                    , r,z,p
                    ,tempXC[i][j][k], tempYC[i][j][k], tempZC[i][j][k] );
          if (Cylindrical) tempXC[i][j][k] *= -1; // z = - theta
        } 
    val /= 3*(nxc)*(nyc)*(nzc);
    fprintf(fd,"\n\n\n");

    if (Cylindrical) {
      grid->curlC2N_cyl(tempX, tempY, tempZ, tempXC, tempYC, tempZC); 
      communicateNodeBC(nxn, nyn, nzn, tempX, 2, 2, 2, 2, 2, 2, vct);
      communicateNodeBC(nxn, nyn, nzn, tempY, 2, 2, 2, 2, 2, 2, vct);
      communicateNodeBC(nxn, nyn, nzn, tempZ, 2, 2, 2, 2, 2, 2, vct);
      grid->divN2C_cyl(tempC, tempX, tempY, tempZ); 
    } else {
      grid->curlC2N(tempX, tempY, tempZ, tempXC, tempYC, tempZC); 
      communicateNodeBC(nxn, nyn, nzn, tempX, 2, 2, 2, 2, 2, 2, vct);
      communicateNodeBC(nxn, nyn, nzn, tempY, 2, 2, 2, 2, 2, 2, vct);
      communicateNodeBC(nxn, nyn, nzn, tempZ, 2, 2, 2, 2, 2, 2, vct);
      grid->divN2C(tempC, tempX, tempY, tempZ); 
    } 
  
    for (int i=1; i<nxc-1; i++)
      for (int j=1; j<nyc-1; j++) 
        for (int k=1; k<nzc-1; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          err += fabs(tempC[i][j][k]);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e\n"
                  , r,z,p
                  , tempC[i][j][k]);
        } 
    err /= (nxc-2)*(nyc-2)*(nzc-2)*val;
    fclose(fd);
  } else {
    if (rank == 0) fprintf(stderr,"# Test div(curl(A)) = 0 (N -> N) :   ");

    sprintf(sitio,"testDivCurl_N2N_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    double val = 0;
    for (int i=0; i<nxn; i++)
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          tempX[i][j][k] = sin(A*r)*cos(B*z);
          tempY[i][j][k] = cos(A*r)*cos(B*z);
          tempZ[i][j][k] = sin(A*r)*cos(B*z);
          val += fabs(tempX[i][j][k]);
          val += fabs(tempY[i][j][k]);
          val += fabs(tempZ[i][j][k]);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e \n"
                    , r,z,p
                    ,tempX[i][j][k], tempY[i][j][k], tempZ[i][j][k] );
          if (Cylindrical) tempX[i][j][k] *= -1; // z = - theta
        } 
    val /= 3*(nxn)*(nyn)*(nzn);
    fprintf(fd,"\n\n\n");

    if (Cylindrical) {
      grid->curlN2C_cyl(tempXC, tempYC, tempZC, tempX, tempY, tempZ); 
      communicateCenterBC(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
      communicateCenterBC(nxc, nyc, nzc, tempYC, 2, 2, 2, 2, 2, 2, vct);
      communicateCenterBC(nxc, nyc, nzc, tempZC, 2, 2, 2, 2, 2, 2, vct);
      grid->divC2N_cyl(temp2X, tempXC, tempYC, tempZC); 
    } else {
      grid->curlN2C(tempXC, tempYC, tempZC, tempX, tempY, tempZ); 
      communicateCenterBC(nxc, nyc, nzc, tempXC, 2, 2, 2, 2, 2, 2, vct);
      communicateCenterBC(nxc, nyc, nzc, tempYC, 2, 2, 2, 2, 2, 2, vct);
      communicateCenterBC(nxc, nyc, nzc, tempZC, 2, 2, 2, 2, 2, 2, vct);
      grid->divC2N(temp2X, tempXC, tempYC, tempZC); 
    } 
  
    for (int i=1; i<nxn-1; i++)
      for (int j=1; j<nyn-1; j++) 
        for (int k=1; k<nzn-1; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          err += fabs(temp2X[i][j][k]);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e\n"
                  , r,z,p
                  , temp2X[i][j][k]);
        } 
    err /= (nxn-2)*(nyn-2)*(nzn-2)*val;
    fclose(fd);

  }
  double totalErr = 0;
  MPI_Allreduce(&err, &totalErr, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (totalErr > 1e-15) {
    if (rank == 0) fprintf(stderr, "# ERROR: test not passed!!!!! (%8.2e) \n",totalErr);
  } else {
    if (rank == 0) fprintf(stderr, "# Test passed: err = %8.2e \n",totalErr);
  }
}

void EMfields3D::testCurlGrad(Grid* grid, VirtualTopology3D* vct, int mode)
{
  double err = 0;
  double errR = 0;
  double errZ = 0;
  double errP = 0;
  static char sitio[256];
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  if (mode == 0) {
    if (rank == 0) fprintf(stderr,"# Test curl(grad(A)) = 0 (C -> C):   ");

    sprintf(sitio,"testCurlGrad_C2C_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    double a = 2*M_PI/Lx;
    double b = 2*M_PI/Ly;
    double val = 0;
   
    for (int i=0; i<nxc; i++)
      for (int j=0; j<nyc; j++) 
        for (int k=0; k<nzc; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          tempC[i][j][k]  = cos(a*r)*sin(b*z);
          val += fabs(tempC[i][j][k]);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e\n"
                  , r,z,p
                  , tempC[i][j][k]);
        } 
    fprintf(fd,"\n\n\n\n");
    val /= nxc*nyc*nzc;

    if (Cylindrical) {
      //for (int j=0; j<nyc; j++) 
      //  for (int k=0; k<nzc; k++) {
      //    tempC[0][j][k] = tempC[1][j][k];
      //  }
      grid->gradC2N_cyl(Ex, Ey, Ez, tempC);   // Electric field grad(Phi)
      grid->curlN2C_cyl(Bxc, Byc, Bzc, Ex, Ey, Ez); // B = curl(E) == 0 since E = grad(Phi)
    } else {
      grid->gradC2N(Ex, Ey, Ez, tempC);   // Electric field grad(Phi)
      grid->curlN2C(Bxc, Byc, Bzc, Ex, Ey, Ez); // B = curl(E) == 0 since E = grad(Phi)
    } 
    
    for (int i=1; i<nxn-1; i++)
      for (int j=1; j<nyn-1; j++) 
        for (int k=1; k<nzn-1; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e %13.6e %13.6e\n"
                  , r,z,p
                  , Ex[i][j][k], Ey[i][j][k], Ez[i][j][k]);
        } 
    fprintf(fd,"\n\n\n\n");

    int ntc = (nxc-2)*(nyc-2)*(nzc-2);
    for (int i=1; i<nxc-1; i++)
      for (int j=1; j<nyc-1; j++) 
        for (int k=1; k<nzc-1; k++) {
          double r = grid->getXC(i,j,k);
          double z = grid->getYC(i,j,k);
          double p = grid->getZC(i,j,k);
          errR += fabs(Bxc[i][j][k]);
          errZ += fabs(Byc[i][j][k]);
          errP += fabs(Bzc[i][j][k]);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e %13.6e %13.6e\n"
                  , r,z,p
                  , Bxc[i][j][k], Byc[i][j][k], Bzc[i][j][k]);
        } 
    errR /= ntc*val;
    errZ /= ntc*val;
    errP /= ntc*val;
    err = (errR + errZ + errP)/3;
    
    fclose(fd);
  } else {
    return;
  }

  double totalErr = 0;
  double totalErrR = 0;
  double totalErrZ = 0;
  double totalErrP = 0;
  MPI_Allreduce(&errR, &totalErrR, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errZ, &totalErrZ, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errP, &totalErrP, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&err, &totalErr, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (totalErr > 1e-15) {
    if (rank == 0) fprintf(stderr, "# ERROR: test not passed!!!!! (%8.2e, %8.2e, %8.2e ->  %8.2e)\n"
                          , totalErrR, totalErrZ, totalErrP, totalErr);
  } else {
    if (rank == 0) fprintf(stderr, "# Test passed: err = %8.2e \n",totalErr);
  }

}
/*! Check if JdotE is equal from the particles and from the fields.
 * It also checks if the variation of the magnetic energy equals the
 * variation of the kinetic energy (and equals to JdotE) */
void EMfields3D::testJdotE(Grid* grid, double deltaK) 
{
  double Een = getEenergy();
  double Ben = getBintenergy();
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  char name[128];
  sprintf(name, "testJdotE_%d.txt",rank);
  FILE* fd = fopen(name,"w");

  double delE = 0;
  double maxErr = 0;
  for (int i=1; i<nxn-1; i++)
    for (int j=1; j<nyn-1; j++) 
      for (int k=1; k<nzn-1; k++) {
        double Jxbar = 0;
        double Jybar = 0;
        double Jzbar = 0;
        for (int s=0; s<ns; s++) { 
          Jxbar += Jxs[s][i][j][k];
          Jybar += Jys[s][i][j][k];
          Jzbar += Jzs[s][i][j][k];
        }
        Jxbar /= grid->getInvVOLn(i, j, k);
        Jybar /= grid->getInvVOLn(i, j, k);
        Jzbar /= grid->getInvVOLn(i, j, k);
        double JE_part   = Jxbar*Exth[i][j][k] + Jybar*Eyth[i][j][k] + Jzbar*Ezth[i][j][k];
        double mex, mey, mez;
        productMassE(&mex, &mey, &mez, Exth, Eyth, Ezth, i, j, k);
        double Jxfield = Jxh[i][j][k] + mex;
        double Jyfield = Jyh[i][j][k] + mey;
        double Jzfield = Jzh[i][j][k] + mez;
        //double Jxfield = mex;
        //double Jyfield = mey;
        //double Jzfield = mez;
        double JE_fields =  Jxfield*Exth[i][j][k] + Jyfield*Eyth[i][j][k] + Jzfield*Ezth[i][j][k];
        double err = fabs(JE_part - JE_fields);
        if (err > maxErr) maxErr = err;
        fprintf(fd, "%2d %2d %2d %13.6e %13.6e %13.6e\n", i,j,k,JE_part, JE_fields, err);
        if (i < nxn-2 && j<nyn-2 && k < nzn-2) delE += JE_fields;
      }
  fclose(fd);

  delE *= dt;
  fprintf(stderr,"TEST JdotE :rank [%d] Max. error %13.6e\n", rank, maxErr);

  MPI_Barrier(MPI_COMM_WORLD);
  if (rank == 0) fprintf(stderr,"Delta Energy: %10.3e(JdotE)  %10.3e(EM) %10.3e (Kinetic)   :%10.3e (vairation) \n"
                                "---------------------------------------------------------------------------------------\n"
                               , delE, (Een+Ben - Eenergy - Benergy), deltaK, (Een+Ben - Eenergy - Benergy)+deltaK);

  Eenergy = Een;
  Benergy = Ben;
}

void EMfields3D::testLaplacian(Grid* grid, VirtualTopology3D* vct, int mode)
{
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  double err = 0;
  double errX = 0;
  double errY = 0;
  double errZ = 0;
  if (mode == 0) {

  } else {
    if (rank == 0) printf("# Test Laplacian Nodes -> Nodes\n");
    static char sitio[256];
    sprintf(sitio,"testLaplacian_N2N_%d.txt",rank);
    FILE* fd = fopen(sitio,"w");

    double a = 2*M_PI/Lx;
    double b = 2*M_PI/Ly;
 
    double avg_val = 0;
    for (int i=0; i<nxn; i++)
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);
          //tempXN[i][j][k] = z*z*r*r*r;
          //tempYN[i][j][k] = z*z*r*r*r;
          //tempZN[i][j][k] = z*z*r*r*r;
          //tempXN[i][j][k] = r*r*r;
          //tempYN[i][j][k] = r*r;
          //tempZN[i][j][k] = r*r*r;
          //tempXN[i][j][k] = r*r*sin(r);
          //tempYN[i][j][k] = cos(r*r);
          //tempZN[i][j][k] = r*r*sin(r);
          tempXN[i][j][k] = r*r*sin(r)*cos(z);
          tempYN[i][j][k] = cos(r*r)*cos(z);
          tempZN[i][j][k] = r*r*sin(r)*cos(z);
          avg_val += fabs(tempXN[i][j][k]);
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e %13.6e %13.6e\n", r,z,p,tempXN[i][j][k],tempYN[i][j][k],tempZN[i][j][k]);
        } 

    fprintf(fd,"\n\n\n\n");
    avg_val /= (nxn*nyn*nzn);

    grid->lapN2N_cyl(tempX, tempY, tempZ, tempXN, tempYN, tempZN, vct);

    int ntn = (nxn-2)*(nyn-2)*(nzn-2);
    for (int i=1; i<nxn-1; i++)
      for (int j=1; j<nyn-1; j++) 
        for (int k=1; k<nzn-1; k++) {
          double r = grid->getXN(i,j,k);
          double z = grid->getYN(i,j,k);
          double p = grid->getZN(i,j,k);

          //double refX = 8*r*z*z + 2*r*r*r;
          //double refY = 9*r*z*z + 2*r*r*r;
          //double refZ = 8*r*z*z + 2*r*r*r;
          //double refX = 8*r;
          //double refY = 4;
          //double refZ = 8*r;
          //double refX = 4*r*cos(r)+2*sin(r)-r*r*sin(r) + 2*sin(r) + r*cos(r) - sin(r);
          //double refY = -2*sin(r*r) - 4*r*r*cos(r*r) - 2*sin(r*r);
          //double refZ = 4*r*cos(r)+2*sin(r)-r*r*sin(r) + 2*sin(r) + r*cos(r) - sin(r);
          double refX = (4*r*cos(r)+2*sin(r)-r*r*sin(r) + 2*sin(r) + r*cos(r) - sin(r))*cos(z) - r*r*sin(r)*cos(z);
          double refY = (-2*sin(r*r) - 4*r*r*cos(r*r) - 2*sin(r*r))*cos(z) - cos(r*r)*cos(z);
          double refZ = (4*r*cos(r)+2*sin(r)-r*r*sin(r) + 2*sin(r) + r*cos(r) - sin(r))*cos(z) - r*r*sin(r)*cos(z);
          double valX = tempX[i][j][k];
          double valY = tempY[i][j][k];
          double valZ = tempZ[i][j][k];
  
          fprintf(fd,"%8.4f %8.4f %8.4f  %13.6e  %13.6e  %13.6e  %13.6e  %13.6e  %13.6e\n", r,z,p, valX, valY, valZ, refX, refY, refZ);
				  errX += fabs(refX-valX);
				  errY += fabs(refY-valY);
				  errZ += fabs(refZ-valZ);
        } 
    fclose(fd);
    errX /= avg_val*ntn;
    errY /= avg_val*ntn;
    errZ /= avg_val*ntn;
  }
  double totalErrZ = 0;
  double totalErrY = 0;
  double totalErrX = 0;
  MPI_Allreduce(&errX, &totalErrX, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errY, &totalErrY, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&errZ, &totalErrZ, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  if (rank == 0) fprintf(stderr,"%3d %3d  %13.6e %13.6e %13.6e\n"
                               ,nxc-2, nyc-2, totalErrX, totalErrY, totalErrZ, (totalErrX+totalErrY+totalErrZ)/3);
}
      
