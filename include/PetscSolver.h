/***************************************************************************
  PetscSolver.h  -  Class to solve the Maxwell equations with PETSc
  -------------------
begin                : 2016
copyright            : 2016 KU Luveun
developers           : Diego Gonzalez
 ***************************************************************************/
#ifdef __WITH_PETSC__

#ifndef PETSCSOLVER_H
#define PETSCSOLVER_H


#include <petscdmda.h>
#include <petscmat.h>
#include <petscksp.h>
#include "Collective.h"
#include "Grid3DCU.h"
#include "EMfields3D.h"
#include "VirtualTopology3D.h"

typedef struct {
    Grid *grid;
    VirtualTopology3D *vct;
    EMfields3D *EMf;
    Collective *col;
  } CtxSolver;

class PetscSolver {
public:
	enum Type {MAXWELL, POISSON};
  PetscSolver(EMfields3D *EMf, Grid* grid, VirtualTopology3D *vct, Collective *col, Type type);
  ~PetscSolver();

  void solveE();


private:
  // Type of solver: Maxwell or Poisson
  Type type;
  // Tolerance
  double tolRel, tolAbs;
  // Dimension of the system
  int dim;
  // Global vectors
  Vec globX, globB;
  // Coefficient Matrix 
  Mat A;
  // Solver
  KSP ksp;
  // Preconditioner
  PC pc;
  // Context for the A*x product
  CtxSolver ctx;
  // Maximum number of iterations
  int iter_max;
};

#endif

extern PetscErrorCode MyMatMult_Maxwell(Mat A,Vec x,Vec y);
extern PetscErrorCode MyMatMult_Poisson(Mat A,Vec x,Vec y);
#endif
