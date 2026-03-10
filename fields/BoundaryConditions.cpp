
#include "EMfields3D.h"

#define NUM_NODE_BC 3
#define NUM_CELL_BC 3

/*
 * Boundary Conditions for B:
 * 0 - perfect conductor modified: B in the first/last NUM_CELL_BC cells is set equal to the next ones inside
 *
 *
 * 1 - magnetic mirror modified: B in the first/last NUM_CELL_BC cells is set  from reference state
 *
 *
 * 2 - B in the first/last NUM_CELL_BC cells is set  from the values in the input file
 *
 *
 * 3 - open boundary (linear extrapolation)
 *
 *
 * Boundary Conditions for E (assuming non Lagrangian):
 *
 * Source in x:
 * 0:  The source in Maxwell equations is set to VxB on the first/last node  in x; here V is the speed of species 0 and B the magnetic field from the input file
 * 1: The source in Maxwell equations is set to E in the reference state
 * 2: The source in Maxwell equations is set to VxB  on the first/last NUM_NODE_BC node in x, with vxB taken from input file.
 * 3: source left as is to continue applying the Maxwell equations, appropriate for open BC without local shock along the boundary
 *
 *Source in y-z:
 * 0,2: The source in Maxwell equations is set to VxB  on the first/last node  in y and z
 * 1: The source is equal to E in the reference state
 * 3: source in last node equal to the next one inside, as needed to try to let a shock slide along the boundary, this avoids boundary issues in the sources
 *
 *
 * Image (operator) in x:
 * 0, 1:  The image in Maxwell equations is set to E on the first/last node  in x
 * 2: The image in Maxwell equations is set to E on the first.last NUM_NODE_BC node in x
 * [1:  Before The newman condition is applied to dEx/dx and the other components are set to zero.]
 * 3: image left as is to continue applying the Maxwell equations, appropriate for open BC without local shock along the boundary
 *
 *Image in y-z:
 * 0,1, 2: The source in Maxwell equations is set to zero on the first/last node  in y and z
 * [1: Before it had the newman condition is applied to dEx/dx and the other components are set to zero. ]
 * 3: image left as is to continue applying the Maxwell equations, appropriate for open BC without local shock along the boundar

 */
void EMfields3D::fixBC_Image(VirtualTopology3D *vct, double ***ImX, double ***ImY, double ***ImZ, double ***nEx, double ***nEy, double ***nEz) {

  // X left
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceXleft == 0 or bcEMfaceXleft == 1) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          ImX[1][j][k] = nEx[1][j][k];
          ImY[1][j][k] = nEy[1][j][k];
          ImZ[1][j][k] = nEz[1][j][k];
        }
    } else if (bcEMfaceXleft == 99) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          ImX[1][j][k] = nEx[1][j][k] - nEx[2][j][k]*0;
          ImY[1][j][k] = nEy[1][j][k];
          ImZ[1][j][k] = nEz[1][j][k];
        }
    } else if (bcEMfaceXleft == 2) {
      for (int i=0; i<NUM_NODE_BC; i++) 
        for (int j=0; j<nyn; j++) 
          for (int k=0; k<nzn; k++) {
            ImX[i+1][j][k] = nEx[i][j][k];
            ImY[i+1][j][k] = nEy[i][j][k];
            ImZ[i+1][j][k] = nEz[i][j][k];
          }
    } else if (bcEMfaceXleft == 3) {
        for (int j=0; j<nyn; j++)
          for (int k=0; k<nzn; k++) {
            ImX[1][j][k] = ImX[2][j][k];
            ImY[1][j][k] = ImY[2][j][k];
            ImZ[1][j][k] = ImZ[2][j][k];
          }
      }else {
      fprintf(stderr,"ERROR: Boundary Im-Xl contitions (%d) not implemented for the fields\n", bcEMfaceXleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // X right
  if (vct->getXright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceXright == 0 or bcEMfaceXright == 1) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          ImX[nxn-2][j][k] = nEx[nxn-2][j][k];
          ImY[nxn-2][j][k] = nEy[nxn-2][j][k];
          ImZ[nxn-2][j][k] = nEz[nxn-2][j][k];
        }
    } else if (bcEMfaceXright == 99) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          ImX[nxn-2][j][k] = nEx[nxn-2][j][k] - nEx[nxn-3][j][k]*0;
          ImY[nxn-2][j][k] = nEy[nxn-2][j][k];
          ImZ[nxn-2][j][k] = nEz[nxn-2][j][k];
        }
    } else if (bcEMfaceXright == 2) {
      for (int i=0; i<NUM_NODE_BC; i++) 
        for (int j=0; j<nyn; j++) 
          for (int k=0; k<nzn; k++) {
            ImX[nxn-2-i][j][k] = nEx[nxn-2-i][j][k];
            ImY[nxn-2-i][j][k] = nEy[nxn-2-i][j][k];
            ImZ[nxn-2-i][j][k] = nEz[nxn-2-i][j][k];
          }
    } else if (bcEMfaceXright == 3) {
          for (int j=0; j<nyn; j++)
            for (int k=0; k<nzn; k++) {
            	ImX[nxn-2][j][k] = ImX[nxn-3][j][k];
            	ImY[nxn-2][j][k] = ImY[nxn-3][j][k];
            	ImZ[nxn-2][j][k] = ImX[nxn-3][j][k];
            }
      } else {
      fprintf(stderr,"ERROR: Boundary Im-Xr contitions (%d) not implemented for the fields\n", bcEMfaceXright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y left
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYleft == 0 or bcEMfaceYleft == 1 or bcEMfaceYleft == 2) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          ImX[i][1][k] = nEx[i][1][k];
          ImY[i][1][k] = nEy[i][1][k];
          ImZ[i][1][k] = nEz[i][1][k];
        }
    } else if (bcEMfaceYleft == 99) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          ImX[i][1][k] = nEx[i][1][k];
          ImY[i][1][k] = nEy[i][1][k] - nEy[i][2][k]*0;
          ImZ[i][1][k] = nEz[i][1][k];
        }
    } else if (bcEMfaceYleft == 3) {
        for (int i=0; i<nxn; i++)
          for (int k=0; k<nzn; k++) {
            ImX[i][1][k] = ImX[i][2][k];
            ImY[i][1][k] = ImY[i][2][k];
            ImZ[i][1][k] = ImZ[i][2][k];
          }
      }
    else {
      fprintf(stderr,"ERROR: Boundary Im-Yl contitions (%d) not implemented for the fields\n", bcEMfaceYleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y right
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYright == 0 or bcEMfaceYright == 1  or bcEMfaceYright == 2) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          ImX[i][nyn-2][k] = nEx[i][nyn-2][k];
          ImY[i][nyn-2][k] = nEy[i][nyn-2][k];
          ImZ[i][nyn-2][k] = nEz[i][nyn-2][k];
        }
    } else if (bcEMfaceYright == 99) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          ImX[i][nyn-2][k] = nEx[i][nyn-2][k];
          ImY[i][nyn-2][k] = nEy[i][nyn-2][k] - nEy[i][nyn-3][k]*0;
          ImZ[i][nyn-2][k] = nEz[i][nyn-2][k];
        }
    }else if (bcEMfaceYright == 3) {
        for (int i=0; i<nxn; i++)
          for (int k=0; k<nzn; k++) {
            ImX[i][nyn-2][k] = ImX[i][nyn-3][k];
            ImY[i][nyn-2][k] = ImY[i][nyn-3][k];
            ImZ[i][nyn-2][k] = ImZ[i][nyn-3][k];
          }
      }
    else {
      fprintf(stderr,"ERROR: Boundary Im-Yr contitions (%d) not implemented for the fields\n", bcEMfaceYright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z left
  if (vct->getZleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZleft == 0 or bcEMfaceZleft == 1  or bcEMfaceZleft == 2 ) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          ImX[i][j][1] = nEx[i][j][1];
          ImY[i][j][1] = nEy[i][j][1];
          ImZ[i][j][1] = nEz[i][j][1];
        }
    } else if (bcEMfaceZleft == 99) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          ImX[i][j][1] = nEx[i][j][1];
          ImY[i][j][1] = nEy[i][j][1];
          ImZ[i][j][1] = nEz[i][j][1] - nEz[i][j][2]*0;
        }
    } else if (bcEMfaceZleft == 3) {
        for (int i=0; i<nxn; i++)
          for (int j=0; j<nyn; j++) {
            ImX[i][j][1] = ImX[i][j][2];
            ImY[i][j][1] = ImY[i][j][2];
            ImZ[i][j][1] = ImZ[i][j][2];
          }
      } else {
      fprintf(stderr,"ERROR: Boundary ImZl contitions (%d) not implemented for the fields\n", bcEMfaceZleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z right
  if (vct->getZright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZright == 0 or bcEMfaceZright == 1 or bcEMfaceZright == 2 ) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          ImX[i][j][nzn-2] = nEx[i][j][nzn-2];
          ImY[i][j][nzn-2] = nEy[i][j][nzn-2];
          ImZ[i][j][nzn-2] = nEz[i][j][nzn-2];
        }
    } else if (bcEMfaceZright == 99) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          ImX[i][j][nzn-2] = nEx[i][j][nzn-2];
          ImY[i][j][nzn-2] = nEy[i][j][nzn-2];
          ImZ[i][j][nzn-2] = nEz[i][j][nzn-2]-nEz[i][j][nzn-3]*0;
        }
    }else if (bcEMfaceZright == 3) {
        for (int i=0; i<nxn; i++)
          for (int j=0; j<nyn; j++) {
            ImX[i][j][nzn-2] = ImX[i][j][nzn-3];
            ImY[i][j][nzn-2] = ImY[i][j][nzn-3];
            ImZ[i][j][nzn-2] = ImZ[i][j][nzn-3];
          }
      }
    else {
      fprintf(stderr,"ERROR: Boundary ImZr contitions (%d) not implemented for the fields\n", bcEMfaceZright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }
}

void EMfields3D::fixBC_Source(VirtualTopology3D *vct, Collective *col, double ***SoX, double ***SoY, double ***SoZ) {

  double vx    = u_bulk;
  double vy    = v_bulk;
  double vz    = w_bulk;
  double tmpBx = Fzro*B0x;
  double tmpBy = Fzro*B0y;
  double tmpBz = Fzro*B0z;
  double tmpEx = vz*Fzro*B0y-vy*Fzro*B0z;
  double tmpEy = vx*Fzro*B0z-vz*Fzro*B0x;
  double tmpEz = vy*Fzro*B0x-vx*Fzro*B0y;

  double valx = 0;
  double valy = 0;
  double valz = 0;

  if (col->getLagrangian() == 1) {
    valx = tmpEx + (vy*tmpBz - vz*tmpBy);
    valy = tmpEy + (vz*tmpBx - vx*tmpBz);
    valz = tmpEz + (vx*tmpBy - vy*tmpBx);
  } else {
    valx = tmpEx;
    valy = tmpEy;
    valz = tmpEz;
  }


  // X left
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceXleft == 0 )  {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          SoX[1][j][k] = valx;
          SoY[1][j][k] = valy;
          SoZ[1][j][k] = valz;
        }

    } else if (bcEMfaceXleft == 1)  {
      for (int j=0; j<nyn; j++)
        for (int k=0; k<nzn; k++) {
          SoX[1][j][k] = Ex_rs[1][j][k];
          SoY[1][j][k] = Ey_rs[1][j][k];
          SoZ[1][j][k] = Ez_rs[1][j][k];
        }
    } else if (bcEMfaceXleft == 2) {
      for (int i=0; i<NUM_NODE_BC; i++) 
        for (int j=0; j<nyn; j++) 
          for (int k=0; k<nzn; k++) {
            SoX[1+i][j][k] = valx;
            SoY[1+i][j][k] = valy;
            SoZ[1+i][j][k] = valz;
          }

    } else if (bcEMfaceXleft == 3) {
    	for (int j=0; j<nyn; j++)
    	        for (int k=0; k<nzn; k++) {
    	          SoX[1][j][k] = SoX[2][j][k];
    	          SoY[1][j][k] = SoY[2][j][k];
    	          SoZ[1][j][k] = SoZ[2][j][k];
            }

      }else {
      fprintf(stderr,"ERROR: Boundary So-Xl contitions (%d) not implemented for the fields\n", bcEMfaceXleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // X right
  if (vct->getXright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceXright == 0) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          SoX[nxn-2][j][k] = valx;
          SoY[nxn-2][j][k] = valy;
          SoZ[nxn-2][j][k] = valz;
        }
    } else if (bcEMfaceXright == 1)  {
        for (int j=0; j<nyn; j++)
          for (int k=0; k<nzn; k++) {
            SoX[nxn-2][j][k] = Ex_rs[nxn-2][j][k];
            SoY[nxn-2][j][k] = Ey_rs[nxn-2][j][k];
            SoZ[nxn-2][j][k] = Ez_rs[nxn-2][j][k];
          }
      } else if (bcEMfaceXright == 2) {
      for (int i=0; i<NUM_NODE_BC; i++) 
        for (int j=0; j<nyn; j++) 
          for (int k=0; k<nzn; k++) {
            SoX[nxn-2-i][j][k] = valx;
            SoY[nxn-2-i][j][k] = valy;
            SoZ[nxn-2-i][j][k] = valz;
          }

    } else if (bcEMfaceXright == 3) {
          for (int j=0; j<nyn; j++)
            for (int k=0; k<nzn; k++) {
              SoX[nxn-2][j][k] = SoX[nxn-3][j][k];
              SoY[nxn-2][j][k] = SoY[nxn-3][j][k];
              SoZ[nxn-2][j][k] = SoZ[nxn-3][j][k];
            }

      } else {
      fprintf(stderr,"ERROR: Boundary So-Xr contitions (%d) not implemented for the fields\n", bcEMfaceXright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y left
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYleft == 0 or bcEMfaceYleft == 2) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          SoX[i][1][k] = valx;
          SoY[i][1][k] = valy;
          SoZ[i][1][k] = valz;
        }
    }else if (bcEMfaceYleft == 1)  {
        for (int i=0; i<nxn; i++)
          for (int k=0; k<nzn; k++) {
            SoX[i][1][k] = Ex_rs[i][1][k];
            SoY[i][1][k] = Ey_rs[i][1][k];
            SoZ[i][1][k] = Ez_rs[i][1][k];
          }
    }else if (bcEMfaceYleft == 3) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          SoX[i][1][k] = SoX[i][2][k];
          SoY[i][1][k] = SoY[i][2][k];
          SoZ[i][1][k] = SoZ[i][2][k];
        }
    }
    else {
      fprintf(stderr,"ERROR: Boundary So-Yl contitions (%d) not implemented for the fields\n", bcEMfaceYleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y right
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYright == 0 or bcEMfaceYright == 2) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          SoX[i][nyn-2][k] = valx;
          SoY[i][nyn-2][k] = valy;
          SoZ[i][nyn-2][k] = valz;
        }
    }
    else if (bcEMfaceYright == 1)  {
            for (int i=0; i<nxn; i++)
              for (int k=0; k<nzn; k++) {
                SoX[i][nyn-2][k] = Ex_rs[i][nyn-2][k];
                SoY[i][nyn-2][k] = Ey_rs[i][nyn-2][k];
                SoZ[i][nyn-2][k] = Ez_rs[i][nyn-2][k];
              }
        }
    else if (bcEMfaceYright == 3) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          SoX[i][nyn-2][k] = SoX[i][nyn-3][k];
          SoY[i][nyn-2][k] = SoY[i][nyn-3][k];
          SoZ[i][nyn-2][k] = SoZ[i][nyn-3][k];
	}
    }
    else {
      fprintf(stderr,"ERROR: Boundary So-Yr contitions (%d) not implemented for the fields\n", bcEMfaceYright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z left
  if (vct->getZleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZleft == 0 or bcEMfaceZleft == 2) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          SoX[i][j][1] = valx;
          SoY[i][j][1] = valy;
          SoZ[i][j][1] = valz;
        }
    }else if (bcEMfaceZleft == 1)  {
    	for (int i=0; i<nxn; i++)
    	        for (int j=0; j<nyn; j++) {
            SoX[i][j][1] = Ex_rs[i][j][1];
            SoY[i][j][1] = Ey_rs[i][j][1];
            SoZ[i][j][1] = Ez_rs[i][j][1];
          }
    } else if (bcEMfaceZleft == 3) {
        for (int i=0; i<nxn; i++)
          for (int j=0; j<nyn; j++) {
            SoX[i][j][1] = SoX[i][j][2];
            SoY[i][j][1] = SoY[i][j][2];
            SoZ[i][j][1] = SoZ[i][j][2];
          }
      }
	else {
      fprintf(stderr,"ERROR: Boundary So-Zl contitions (%d) not implemented for the fields\n", bcEMfaceZleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z right
  if (vct->getZright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZright == 0 or bcEMfaceZright == 2) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          SoX[i][j][nzn-2] = valx;
          SoY[i][j][nzn-2] = valy;
          SoZ[i][j][nzn-2] = valz;
        }
    } else if (bcEMfaceZright == 1)  {
    	for (int i=0; i<nxn; i++)
    	        for (int j=0; j<nyn; j++) {
            SoX[i][j][nzn-2] = Ex_rs[i][j][nzn-2];
            SoY[i][j][nzn-2] = Ey_rs[i][j][nzn-2];
            SoZ[i][j][nzn-2] = Ez_rs[i][j][nzn-2];
          }
    } else if (bcEMfaceZright == 3) {
        for (int i=0; i<nxn; i++)
          for (int j=0; j<nyn; j++) {
            SoX[i][j][nzn-2] = SoX[i][j][nzn-3];
            SoY[i][j][nzn-2] = SoY[i][j][nzn-3];
            SoZ[i][j][nzn-2] = SoZ[i][j][nzn-3];
          }
      }else {
      fprintf(stderr,"ERROR: Boundary So-Zr contitions (%d) not implemented for the fields\n", bcEMfaceZright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

}

void EMfields3D::fixBC_B(VirtualTopology3D *vct, Collective *col) {

  double vx    = u_bulk;
  double vy    = v_bulk;
  double vz    = w_bulk;
  double tmpBx = Fzro*B0x;
  double tmpBy = Fzro*B0y;
  double tmpBz = Fzro*B0z;
  double tmpEx = vz*Fzro*B0y-vy*Fzro*B0z;
  double tmpEy = vx*Fzro*B0z-vz*Fzro*B0x;
  double tmpEz = vy*Fzro*B0x-vx*Fzro*B0y;

  //cout << Fzro << " tmpEx= " << tmpEx  << " tmpEy= " << tmpEy << " tmpEz= " << tmpEz << endl;

  double valx = 0;
  double valy = 0;
  double valz = 0;

  double* vect;
  vect= new double[NUM_CELL_BC];
  double lin_reg0, lin_reg1;

  if (col->getLagrangian() == 1) {
    valx = tmpEx + (vy*tmpBz - vz*tmpBy);
    valy = tmpEy + (vz*tmpBx - vx*tmpBz);
    valz = tmpEz + (vx*tmpBy - vy*tmpBx);
  } else {
    valx = tmpEx;
    valy = tmpEy;
    valz = tmpEz;
  }

  // X left
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
	  if (bcEMfaceXleft == 0) {
		  for (int i=0; i<NUM_CELL_BC; i++)
			  for (int j=0; j<nyc; j++)
				  for (int k=0; k<nzc; k++) {
					  Bxc[i][j][k] = Bxc[i+NUM_CELL_BC][j][k];
					  Byc[i][j][k] = Byc[i+NUM_CELL_BC][j][k];
					  Bzc[i][j][k] = Bzc[i+NUM_CELL_BC][j][k];
				  }
	  }
    else if (bcEMfaceXleft == 1) {
    	for (int i=0; i<NUM_CELL_BC; i++)
        for (int j=0; j<nyc; j++)
          for (int k=0; k<nzc; k++) {
            Bxc[i][j][k] = Bxc_rs[i][j][k];
            Byc[i][j][k] = Byc_rs[i][j][k];
            Bzc[i][j][k] = Bzc_rs[i][j][k];
          }
    }
    else if (bcEMfaceXleft == 2) {
      for (int i=0; i<NUM_CELL_BC; i++)
        for (int j=0; j<nyc; j++) 
          for (int k=0; k<nzc; k++) {
            Bxc[i][j][k] = tmpBx;
            Byc[i][j][k] = tmpBy;
            Bzc[i][j][k] = tmpBz;
          }
    } else if (bcEMfaceXleft == 3) {

    	for (int j=0; j<nyc; j++)
    	          for (int k=0; k<nzc; k++) {
    	        	 for (int i=0; i<NUM_CELL_BC; i++)
    				vect[i] = Bxc[i+1][j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			//cout << "Bxc: "<< lin_reg0 <<"  "<< lin_reg1<<endl;
    			Bxc[0][j][k] = lin_reg0 - lin_reg1;

    			for (int i=0; i<NUM_CELL_BC; i++)
    				vect[i] = Byc[i+1][j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			//cout << "Byc: "<< lin_reg0 <<"  "<< lin_reg1<<endl;
    			Byc[0][j][k] = lin_reg0 - lin_reg1;

    			for (int i=0; i<NUM_CELL_BC; i++)
    				vect[i] = Bzc[i+1][j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			//cout << "Bzc: "<< lin_reg0 <<"  "<< lin_reg1<<endl;
    			Bzc[0][j][k] = lin_reg0 - lin_reg1;

            }
      }else {
      fprintf(stderr,"ERROR: Boundary B-Xl contitions (%d) not implemented for the fields\n", bcEMfaceXleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // X right
  if (vct->getXright_neighbor() == MPI_PROC_NULL) {
	  if (bcEMfaceXright == 0) {
		  for (int i=0; i<NUM_CELL_BC; i++)
			  for (int j=0; j<nyc; j++)
				  for (int k=0; k<nzc; k++) {
					  Bxc[nxc-1-i][j][k] = Bxc[nxc-1-i-NUM_CELL_BC][j][k];
					  Byc[nxc-1-i][j][k] = Byc[nxc-1-i-NUM_CELL_BC][j][k];
					  Bzc[nxc-1-i][j][k] = Bzc[nxc-1-i-NUM_CELL_BC][j][k];
				  }
	  }
    else if (bcEMfaceXright == 1) {
    	for (int i=0; i<NUM_CELL_BC; i++)
    	        for (int j=0; j<nyc; j++)
    	          for (int k=0; k<nzc; k++) {
    	            Bxc[nxc-1-i][j][k] = Bxc_rs[nxc-1-i][j][k];
    	            Byc[nxc-1-i][j][k] = Byc_rs[nxc-1-i][j][k];
    	            Bzc[nxc-1-i][j][k] = Bzc_rs[nxc-1-i][j][k];
    	          }
    }
    else if (bcEMfaceXright == 2) {
      for (int i=0; i<NUM_CELL_BC; i++)
        for (int j=0; j<nyc; j++) 
          for (int k=0; k<nzc; k++) {
            Bxc[nxc-1-i][j][k] = tmpBx;
            Byc[nxc-1-i][j][k] = tmpBy;
            Bzc[nxc-1-i][j][k] = tmpBz;
          }
    } else if (bcEMfaceXright == 3) {

    	for (int j=0; j<nyc; j++)
    	          for (int k=0; k<nzc; k++) {
    	        	 for (int i=0; i<NUM_CELL_BC; i++)
    				vect[i] = Bxc[nxc-2-i][j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bxc[nxc-1][j][k] = lin_reg0 - lin_reg1;


    			for (int i=0; i<NUM_CELL_BC; i++)
    				vect[i] = Byc[nxc-2-i][j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Byc[nxc-1][j][k] = lin_reg0 - lin_reg1;

    			for (int i=0; i<NUM_CELL_BC; i++)
    				vect[i] = Bzc[nxc-2-i][j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bzc[nxc-1][j][k] = lin_reg0 - lin_reg1;

    		}
     } else {
      fprintf(stderr,"ERROR: Boundary X-Xr contitions (%d) not implemented for the fields\n", bcEMfaceXright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y left
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYleft == 0) {
   	 for (int j=0; j<NUM_CELL_BC; j++)
   	        for (int i=0; i<nxc; i++)
   	          for (int k=0; k<nzc; k++) {
   	            Bxc[i][j][k] = Bxc[i][j + NUM_CELL_BC][k];
   	            Byc[i][j][k] = Byc[i][j + NUM_CELL_BC][k];
   	            Bzc[i][j][k] = Bzc[i][j + NUM_CELL_BC][k];
   	          }
    }
    else if (bcEMfaceYleft == 1) {
    	 for (int j=0; j<NUM_CELL_BC; j++)
    	        for (int i=0; i<nxc; i++)
    	          for (int k=0; k<nzc; k++) {
    	            Bxc[i][j][k] = Bxc_rs[i][j][k];
    	            Byc[i][j][k] = Byc_rs[i][j][k];
    	            Bzc[i][j][k] = Bzc_rs[i][j][k];
    	          }
    }
    else if (bcEMfaceYleft == 2) {
      for (int j=0; j<NUM_CELL_BC; j++)
        for (int i=0; i<nxc; i++) 
          for (int k=0; k<nzc; k++) {
            Bxc[i][j][k] = tmpBx;
            Byc[i][j][k] = tmpBy;
            Bzc[i][j][k] = tmpBz;
          }

    } else if (bcEMfaceYleft == 3) {

    	for (int i=0; i<nxc; i++)
    		for (int k=0; k<nzc; k++){
    			for (int j=0; j<NUM_CELL_BC; j++)
    				vect[j] = Bxc[i][j+1][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			//cout << "Bxc: "<< lin_reg0 <<"  "<< lin_reg1<<endl;
    			Bxc[i][0][k] = lin_reg0 - lin_reg1;

    			for (int j=0; j<NUM_CELL_BC; j++)
    				vect[j] = Byc[i][j+1][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			//cout << "Byc: "<< lin_reg0 <<"  "<< lin_reg1<<endl;
    			Byc[i][0][k] = lin_reg0 - lin_reg1;

    			for (int j=0; j<NUM_CELL_BC; j++)
    				vect[j] = Bzc[i][j+1][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			//cout << "Bzc: "<< lin_reg0 <<"  "<< lin_reg1<<endl;
    			Bzc[i][0][k] = lin_reg0 - lin_reg1;

            }
      }else {
      fprintf(stderr,"ERROR: Boundary B-Yl contitions (%d) not implemented for the fields\n", bcEMfaceYleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y right
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYright == 0) {
      	 for (int j=0; j<NUM_CELL_BC; j++)
       	        for (int i=0; i<nxc; i++)
       	          for (int k=0; k<nzc; k++) {
       	            Bxc[i][nyc-1-j][k] = Bxc[i][nyc-1-j- NUM_CELL_BC][k];
       	            Byc[i][nyc-1-j][k] = Byc[i][nyc-1-j- NUM_CELL_BC][k];
       	            Bzc[i][nyc-1-j][k] = Bzc[i][nyc-1-j- NUM_CELL_BC][k];
       	          }
    }
    else if (bcEMfaceYright == 1) {
    	 for (int j=0; j<NUM_CELL_BC; j++)
    	        for (int i=0; i<nxc; i++)
    	          for (int k=0; k<nzc; k++) {
    	            Bxc[i][nyc-1-j][k] = Bxc_rs[i][nyc-1-j][k];
    	            Byc[i][nyc-1-j][k] = Byc_rs[i][nyc-1-j][k];
    	            Bzc[i][nyc-1-j][k] = Bzc_rs[i][nyc-1-j][k];
    	          }
    }
    else if (bcEMfaceYright == 2) {
      for (int j=0; j<NUM_CELL_BC; j++)
        for (int i=0; i<nxc; i++) 
          for (int k=0; k<nzc; k++) {
            Bxc[i][nyc-1-j][k] = tmpBx;
            Byc[i][nyc-1-j][k] = tmpBy;
            Bzc[i][nyc-1-j][k] = tmpBz;
          }

    } else if (bcEMfaceYright == 3) {

    	for (int i=0; i<nxc; i++)
    		for (int k=0; k<nzc; k++){
    			for (int j=0; j<NUM_CELL_BC; j++)
    				vect[j] = Bxc[i][nyc-2-j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bxc[i][nyc-1][k] = lin_reg0 - lin_reg1;


    			for (int j=0; j<NUM_CELL_BC; j++)
    				vect[j] = Byc[i][nyc-2-j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Byc[i][nyc-1][k] = lin_reg0 - lin_reg1;

    			for (int j=0; j<NUM_CELL_BC; j++)
    				vect[j] = Bzc[i][nyc-2-j][k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bzc[i][nyc-1][k] = lin_reg0 - lin_reg1;

    		}
     } else {
      fprintf(stderr,"ERROR: Boundary B-Yr contitions (%d) not implemented for the fields\n", bcEMfaceYright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z left
  if (vct->getZleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZleft == 0) {
    	for (int k=0; k<NUM_CELL_BC; k++)
    	        for (int i=0; i<nxc; i++)
    	          for (int j=0; j<nyc; j++) {
    	            Bxc[i][j][k] = Bxc[i][j][k+NUM_CELL_BC];
    	            Byc[i][j][k] = Byc[i][j][k+NUM_CELL_BC];
    	            Bzc[i][j][k] = Bzc[i][j][k+NUM_CELL_BC];
    	          }
    }
    else if (bcEMfaceZleft == 1) {
    	for (int k=0; k<NUM_CELL_BC; k++)
    	        for (int i=0; i<nxc; i++)
    	          for (int j=0; j<nyc; j++) {
    	            Bxc[i][j][k] = Bxc_rs[i][j][k];
    	            Byc[i][j][k] = Byc_rs[i][j][k];
    	            Bzc[i][j][k] = Bzc_rs[i][j][k];
    	          }
    }
    else if (bcEMfaceZleft == 2) {
      for (int k=0; k<NUM_CELL_BC; k++)
        for (int i=0; i<nxc; i++) 
          for (int j=0; j<nyc; j++) {
            Bxc[i][j][k] = tmpBx;
            Byc[i][j][k] = tmpBy;
            Bzc[i][j][k] = tmpBz;
          }
    } else if (bcEMfaceZleft == 3) {
        for (int i=0; i<nxc; i++)
          for (int j=0; j<nyc; j++){
        	  for (int k=0; k<NUM_CELL_BC; k++)
    				vect[k] = Bxc[i][j][k+1];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bxc[i][j][0] = lin_reg0 - lin_reg1;

    			for (int k=0; k<NUM_CELL_BC; k++)
    				vect[k] = Byc[i][j][k+1];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Byc[i][j][0] = lin_reg0 - lin_reg1;

    			for (int k=0; k<NUM_CELL_BC; k++)
    				vect[k] = Bzc[i][j][k+1];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bzc[i][j][0] = lin_reg0 - lin_reg1;

            }
      }
    else {
      fprintf(stderr,"ERROR: Boundary B-Zl contitions (%d) not implemented for the fields\n", bcEMfaceZleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z right
  if (vct->getZright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZright == 0) {
    	for (int k=0; k<NUM_CELL_BC; k++)
    	        for (int i=0; i<nxc; i++)
    	          for (int j=0; j<nyc; j++) {
    	            Bxc[i][j][nzc-1-k] = Bxc[i][j][nzc-1-k-NUM_CELL_BC];
    	            Byc[i][j][nzc-1-k] = Byc[i][j][nzc-1-k-NUM_CELL_BC];
    	            Bzc[i][j][nzc-1-k] = Bzc[i][j][nzc-1-k-NUM_CELL_BC];
    	          }
    }
    else if (bcEMfaceZright == 1) {
    	for (int k=0; k<NUM_CELL_BC; k++)
    	        for (int i=0; i<nxc; i++)
    	          for (int j=0; j<nyc; j++) {
    	            Bxc[i][j][nzc-1-k] = Bxc_rs[i][j][nzc-1-k];
    	            Byc[i][j][nzc-1-k] = Byc_rs[i][j][nzc-1-k];
    	            Bzc[i][j][nzc-1-k] = Bzc_rs[i][j][nzc-1-k];
    	          }
    }
    else if (bcEMfaceZright == 2) {
      for (int k=0; k<NUM_CELL_BC; k++)
        for (int i=0; i<nxc; i++) 
          for (int j=0; j<nyc; j++) {
            Bxc[i][j][nzc-1-k] = tmpBx;
            Byc[i][j][nzc-1-k] = tmpBy;
            Bzc[i][j][nzc-1-k] = tmpBz;
          }
    } else if (bcEMfaceZright == 3) {
        for (int i=0; i<nxc; i++)
           for (int j=0; j<nyc; j++){
        	   for (int k=0; k<NUM_CELL_BC; k++)
    				vect[k] = Bxc[i][j][nzc-2-k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bxc[i][j][nzc-1] = lin_reg0 - lin_reg1;


    			for (int k=0; k<NUM_CELL_BC; k++)
    				vect[k] = Byc[i][j][nzc-2-k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Byc[i][j][nzc-1] = lin_reg0 - lin_reg1;

    			for (int k=0; k<NUM_CELL_BC; k++)
    				vect[k] = Bzc[i][j][nzc-2-k];
    			estimate_coef(vect, NUM_CELL_BC, lin_reg0, lin_reg1);
    			Bzc[i][j][nzc-1] = lin_reg0 - lin_reg1;
    		}
      }
    else {
      fprintf(stderr,"ERROR: Boundary B-Zr contitions (%d) not implemented for the fields\n", bcEMfaceZright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }
}


void EMfields3D::fixBC_E(VirtualTopology3D *vct,  Collective *col) 
{

  double ut0 = col->getU0(0);
  double vt0 = col->getV0(0);
  double wt0 = col->getW0(0);

  double tmpBx = Fzro*B0x;
  double tmpBy = Fzro*B0y;
  double tmpBz = Fzro*B0z;
  double tmpEx = wt0*Fzro*B0y-vt0*Fzro*B0z;
  double tmpEy = ut0*Fzro*B0z-wt0*Fzro*B0x;
  double tmpEz = vt0*Fzro*B0x-ut0*Fzro*B0y;

  double valx, valy, valz;
  if (col->getLagrangian() == 1) {
    double vx = u_bulk;
    double vy = v_bulk;
    double vz = w_bulk;
    valx = tmpEx + (vy*tmpBz - vz*tmpBy);
    valy = tmpEy + (vz*tmpBx - vx*tmpBz);
    valz = tmpEz + (vx*tmpBy - vy*tmpBx);
  } else {
    valx = tmpEx;
    valy = tmpEy;
    valz = tmpEz;
  }




  // X left
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceXleft == 0) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          Exth[1][j][k] = valx;
          Eyth[1][j][k] = valy;
          Ezth[1][j][k] = valz;
        }
    } else if (bcEMfaceXleft == 2) {
      for (int i=0; i<NUM_NODE_BC; i++) 
        for (int j=0; j<nyn; j++) 
          for (int k=0; k<nzn; k++) {
            Exth[i][j][k] = valx;
            Eyth[i][j][k] = valy;
            Ezth[i][j][k] = valz;
          }

    } else {
      fprintf(stderr,"ERROR: Boundary Eth-Xl contitions (%d) not implemented for the fields\n", bcEMfaceXleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // X right
  if (vct->getXright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceXright == 0) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          Exth[nxn-2][j][k] = valx;
          Eyth[nxn-2][j][k] = valy;
          Ezth[nxn-2][j][k] = valz;
        }
    } else if (bcEMfaceXright == 2) {
      for (int i=0; i<NUM_NODE_BC; i++) 
        for (int j=0; j<nyn; j++) 
          for (int k=0; k<nzn; k++) {
            Exth[nxn-1-i][j][k] = valx;
            Eyth[nxn-1-i][j][k] = valy;
            Ezth[nxn-1-i][j][k] = valz;
          }

    } else {
      fprintf(stderr,"ERROR: Boundary Eth-Xr contitions (%d) not implemented for the fields\n", bcEMfaceXright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y left
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYleft == 0) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          Exth[i][1][k] = valx;
          Eyth[i][1][k] = valy;
          Ezth[i][1][k] = valz;
        }
    } else if (bcEMfaceXright == 2) {
      for (int j=0; j<NUM_NODE_BC; j++) 
        for (int i=0; i<nxn; i++) 
          for (int k=0; k<nzn; k++) {
            Exth[i][j][k] = valx;
            Eyth[i][j][k] = valy;
            Ezth[i][j][k] = valz;
          }
    } else {
      fprintf(stderr,"ERROR: Boundary Eth-Xr contitions (%d) not implemented for the fields\n", bcEMfaceYleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Y right
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceYright == 0) {
      for (int i=0; i<nxn; i++) 
        for (int k=0; k<nzn; k++) {
          Exth[i][nyn-2][k] = valx;
          Eyth[i][nyn-2][k] = valy;
          Ezth[i][nyn-2][k] = valz;
        }
    } else if (bcEMfaceYright == 2) {
      for (int j=0; j<NUM_NODE_BC; j++) 
        for (int i=0; i<nxn; i++) 
          for (int k=0; k<nzn; k++) {
            Exth[i][nyn-1-j][k] = valx;
            Eyth[i][nyn-1-j][k] = valy;
            Ezth[i][nyn-1-j][k] = valz;
          }
    } else {
      fprintf(stderr,"ERROR: Boundary Eth-Yr contitions (%d) not implemented for the fields\n", bcEMfaceYright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z left
  if (vct->getZleft_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZleft == 0) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          Exth[i][j][1] = valx;
          Eyth[i][j][1] = valy;
          Ezth[i][j][1] = valz;
        }
    } else if (bcEMfaceZleft == 2) {
      for (int k=0; k<NUM_NODE_BC; k++) 
        for (int i=0; i<nxn; i++) 
          for (int j=0; j<nyn; j++) {
            Exth[i][j][k] = valx;
            Eyth[i][j][k] = valy;
            Ezth[i][j][k] = valz;
          }
    } else {
      fprintf(stderr,"ERROR: Boundary Eth-Zl contitions (%d) not implemented for the fields\n", bcEMfaceZleft);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

  // Z right
  if (vct->getZright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceZright == 0 || bcEMfaceZright == 1) {
      for (int i=0; i<nxn; i++) 
        for (int j=0; j<nyn; j++) {
          Exth[i][j][nzn-2] = valx;
          Eyth[i][j][nzn-2] = valy;
          Ezth[i][j][nzn-2] = valz;
        }
    } else if (bcEMfaceZright == 2) {
      for (int k=0; k<NUM_NODE_BC; k++) 
        for (int i=0; i<nxn; i++) 
          for (int j=0; j<nyn; j++) {
            Exth[i][j][nzn-1-k] = valx;
            Eyth[i][j][nzn-1-k] = valy;
            Ezth[i][j][nzn-1-k] = valz;
          }
    } else {
      fprintf(stderr,"ERROR: Boundary Eth-Zr contitions (%d) not implemented for the fields\n", bcEMfaceZright);
      MPI_Abort(MPI_COMM_WORLD, -1);
    }
  }

}

/********************************************************************************************************
 * CYLINDRICAL COORDINATES
 * Fix the boundary conditions for r=0. BC are only needed for the electric field.

 */
void EMfields3D::fixBC_Cyl_Source(double ***SoX, double ***SoY, double ***SoZ) 
{
  if (xStart == 0) {
    for (int j=0; j<nyn; j++) 
      for (int k=0; k<nzn; k++) {
        SoX[1][j][k] = 0;
        SoY[1][j][k] = 0;
        SoZ[1][j][k] = 0;
      }
  }

  if (xEnd == Lx) {
    if (bcEMfaceXright == 0 || bcEMfaceXright == 1) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          SoX[nxn-2][j][k] = 0.0;
          SoY[nxn-2][j][k] = 0.0;
          SoZ[nxn-2][j][k] = 0.0;
        }
    }
  }
}

void EMfields3D::fixBC_Cyl_Image(VirtualTopology3D *vct, double ***ImX, double ***ImY, double ***ImZ, double ***nEx, double ***nEy, double ***nEz) {

  // X left
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
    for (int j=0; j<nyn; j++) 
      for (int k=0; k<nzn; k++) {
        ImX[1][j][k] = nEx[1][j][k];
        ImY[1][j][k] = nEy[1][j][k]-nEy[2][j][k];
        ImZ[1][j][k] = nEz[1][j][k];
      }
  }

  // X right
  if (vct->getXright_neighbor() == MPI_PROC_NULL) {
    if (bcEMfaceXright == 0) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          ImX[nxn-2][j][k] = nEx[nxn-2][j][k];
          ImY[nxn-2][j][k] = nEy[nxn-2][j][k];
          ImZ[nxn-2][j][k] = nEz[nxn-2][j][k];
        }
    } else if (bcEMfaceXright == 1) {
      for (int j=0; j<nyn; j++) 
        for (int k=0; k<nzn; k++) {
          ImX[nxn-2][j][k] = nEx[nxn-2][j][k] - nEx[nxn-3][j][k];
          ImY[nxn-2][j][k] = nEy[nxn-2][j][k];
          ImZ[nxn-2][j][k] = nEz[nxn-2][j][k];
        }
    }
  }
}

void EMfields3D::fixBC_Cyl_B(VirtualTopology3D *vct) {

  // X left
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
    for (int j=0; j<nyc; j++) 
      for (int k=0; k<nzc; k++) {
        Bxc[1][j][k] = 0;
        Byc[1][j][k] = Byc[2][j][k];
        Bzc[1][j][k] = 0;
      }
  }
}

// Boundary conditions for the field from the Poisson Equation:
//   dEx/dx = dEx/dy = dEx/dz = 0
//   dEy/dx = dEy/dy = dEy/dz = 0
//   dEz/dx = dEz/dy = dEz/dz = 0
void EMfields3D::BC_E_Poisson(VirtualTopology3D *vct, double ***eX, double ***eY, double ***eZ) {
  // X
  if (vct->getXleft_neighbor() == MPI_PROC_NULL) {
    if (Cylindrical == 0) {
      for(int j=0; j<nyn; j++)
        for(int k=0; k<nzn; k++)  {
          eX[1][j][k] = eX[2][j][k];
          eY[1][j][k] = eY[2][j][k];
          eZ[1][j][k] = eZ[2][j][k];
        }
    }
  }
  if (vct->getXright_neighbor() == MPI_PROC_NULL) {
    for(int j=0; j<nyn; j++)
      for(int k=0; k<nzn; k++)  {
        eX[nxn-2][j][k] = eX[nxn-3][j][k];
        eY[nxn-2][j][k] = eY[nxn-3][j][k];
        eZ[nxn-2][j][k] = eZ[nxn-3][j][k];
      }
  }
  // Y
  if (vct->getYleft_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxn; i++)
      for(int k=0; k<nzn; k++)  {
        eX[i][1][k]     = eX[i][2][k];
        eY[i][1][k]     = eY[i][2][k];
        eZ[i][1][k]     = eZ[i][2][k];
      }
  }
  if (vct->getYright_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxn; i++)
      for(int k=0; k<nzn; k++)  {
        eX[i][nyn-2][k] = eX[i][nyn-3][k];
        eY[i][nyn-2][k] = eY[i][nyn-3][k];
        eZ[i][nyn-2][k] = eZ[i][nyn-3][k];
      }
  }
  // Z
  if (vct->getZleft_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxn; i++)
      for(int j=0; j<nyn; j++) {
        eX[i][j][1] = eX[i][j][2];
        eY[i][j][1] = eY[i][j][2];
        eZ[i][j][1] = eZ[i][j][2];
      }
  }
  if (vct->getZright_neighbor() == MPI_PROC_NULL) {
    for(int i=0; i<nxn; i++)
      for(int j=0; j<nyn; j++) {
        eX[i][j][nzn-2] = eX[i][j][nzn-3];
        eY[i][j][nzn-2] = eY[i][j][nzn-3];
        eZ[i][j][nzn-2] = eZ[i][j][nzn-3];
      }
  }

}

/* ====================================== */
/* FIX SOURCE AND IMAGE INSIDE THE PLANET */
/* ====================================== */

void EMfields3D::fixBC_PlanetImage(VirtualTopology3D *vct, Collective *col, Grid *grid, double ***ImX, double ***ImY, double ***ImZ, double ***nEx, double ***nEy, double ***nEz) {

  double xc = col->getx_center();
  double yc = col->gety_center();
  double zc = col->getz_center();
  double L2 = col->getL_square() * col->getL_square();

  bool twodim = false;
  if ( nzn == 4) twodim = true;

  for (int i=0; i<nxn; i++) 
    for (int j=0; j<nyn; j++) 
      for (int k=0; k<nzn; k++) {
        double x = grid->getXN(i,j,k);
        double y = grid->getYN(i,j,k);
        double z = grid->getZN(i,j,k);
        double rx = x-xc;
        double ry = y-yc;
        double rz = z-zc;
        if (twodim) rz = 0.0;
  
        double r = rx*rx + ry*ry + rz*rz;

        if (r<L2) {
          ImX[i][j][k] = nEx[i][j][k];
          ImY[i][j][k] = nEy[i][j][k];
          ImZ[i][j][k] = nEz[i][j][k];
        }
      }

}

void EMfields3D::fixBC_PlanetSource(VirtualTopology3D *vct, Collective *col, Grid *grid, double ***SoX, double ***SoY, double ***SoZ) {

  double ut0 = u_bulk;
  double vt0 = v_bulk;
  double wt0 = w_bulk;

  double tmpBx = 0.0;//Fzro*B0x;
  double tmpBy = 0.0;//Fzro*B0y;
  double tmpBz = 0.0;//Fzro*B0z;
  double tmpEx = 0.0;
  double tmpEy = 0.0;
  double tmpEz = 0.0;

  double valx, valy, valz;
  if (col->getLagrangian() == 1) {
    double vx = u_bulk;
    double vy = v_bulk;
    double vz = w_bulk;
    valx = tmpEx + (vy*tmpBz - vz*tmpBy);
    valy = tmpEy + (vz*tmpBx - vx*tmpBz);
    valz = tmpEz + (vx*tmpBy - vy*tmpBx);
  } else {
    valx = tmpEx;
    valy = tmpEy;
    valz = tmpEz;
  }

  double xc = col->getx_center();
  double yc = col->gety_center();
  double zc = col->getz_center();
  double L2 = 1.1*col->getL_square() * 1.1*col->getL_square();

  bool twodim = false;
  if ( nzn == 4) twodim = true;

  for (int i=0; i<nxn; i++) 
    for (int j=0; j<nyn; j++) 
      for (int k=0; k<nzn; k++) {
        double x  = grid->getXN(i,j,k);
        double y  = grid->getYN(i,j,k);
        double z  = grid->getZN(i,j,k);
        double rx = x-xc;
        double ry = y-yc;
        double rz = z-zc;
        if (twodim) rz = 0.0;
  
        double r = rx*rx + ry*ry + rz*rz;

        if (r<L2) {
          SoX[i][j][k] = valx*(r/L2);
          SoY[i][j][k] = valy*(r/L2);
          SoZ[i][j][k] = valz*(r/L2);
        }
      }
}

void EMfields3D::fixBC_Planet_B(VirtualTopology3D *vct, Collective *col, Grid *grid) {

  double xc = col->getx_center();
  double yc = col->gety_center();
  double zc = col->getz_center();
  double L2 = col->getL_square() * col->getL_square();

  bool twodim = false;
  if ( nzn == 4) twodim = true;

  for (int i=0; i<nxc; i++) 
    for (int j=0; j<nyc; j++) 
      for (int k=0; k<nzc; k++) {
        double x = grid->getXC(i,j,k);
        double y = grid->getYC(i,j,k);
        double z = grid->getZC(i,j,k);
        double rx = x-xc;
        double ry = y-yc;
        double rz = z-zc;
        if (twodim) rz = 0.0;
  
        double r = rx*rx + ry*ry + rz*rz;

        if (r<L2) {
          Bxc[i][j][k] = 0.0;
          Byc[i][j][k] = 0.0;
          Bzc[i][j][k] = 0.0;
        }
      }

  for (int i=0; i<nxn; i++) 
    for (int j=0; j<nyn; j++) 
      for (int k=0; k<nzn; k++) {
        double x = grid->getXN(i,j,k);
        double y = grid->getYN(i,j,k);
        double z = grid->getZN(i,j,k);
        double rx = x-xc;
        double ry = y-yc;
        double rz = z-zc;
        if (twodim) rz = 0.0;
  
        double r = rx*rx + ry*ry + rz*rz;

        if (r<L2) {
          Bxn[i][j][k] = 0.0;
          Byn[i][j][k] = 0.0;
          Bzn[i][j][k] = 0.0;
        }
      }
}

