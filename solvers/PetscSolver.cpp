#include "PetscSolver.h"

/******************************************************************************/
/*   Field Solver using PETSc.                                                */
/*                                                                            */
/* Matrix-free method                                                         */
/* It uses the original routines MaxwellImage and MaxwellSources              */
/* in EMfields3D.                                                             */
/*                                                                            */
/* Diego Gonzalez                                                             */
/* May 2016                                                                   */
/*                                                                            */
/******************************************************************************/
#ifdef __WITH_PETSC__
extern PetscErrorCode InitialGuess(KSP ksp ,Vec b ,void* ctx) ;
PetscSolver::PetscSolver(EMfields3D *EMf, Grid* grid, VirtualTopology3D *vct, Collective *col, Type _type)
{
  PetscInitialize(NULL, NULL, NULL, NULL);

  iter_max = col->getNiterGMRES();

  type = _type;
  ctx.EMf  = EMf;
  ctx.grid = grid;
  ctx.vct = vct;
  ctx.col = col;

  int nxn = grid->getNXN();
  int nyn = grid->getNYN();
  int nzn = grid->getNZN();
  int nxc = nxn - 1;
  int nyc = nyn - 1;
  int nzc = nzn - 1;
  tolAbs = 1e-17;
  if (type == MAXWELL) {
    dim = 3*(nxn - 2) * (nyn - 2) * (nzn - 2) + 3*(nxc - 2) * (nyc - 2) * (nzc - 2);
    dim = 3*(nxn - 2) * (nyn - 2) * (nzn - 2);
    tolRel = col->getGMREStol();

    // Create the coefficient matrix
    MatCreateShell(PETSC_COMM_WORLD ,dim ,dim, PETSC_DETERMINE, PETSC_DETERMINE, &ctx, &A);
    MatShellSetOperation(A, MATOP_MULT, (void(*)(void))MyMatMult_Maxwell);
    MatSetFromOptions(A);  /*must be called*/
  } else if (type == POISSON){
    dim = (nxc - 2) * (nyc - 2) * (nzc - 2);
    tolRel = col->getPOISStol();

    // Create the coefficient matrix
    MatCreateShell(PETSC_COMM_WORLD ,dim ,dim, PETSC_DETERMINE, PETSC_DETERMINE, &ctx, &A);
    MatShellSetOperation(A, MATOP_MULT, (void(*)(void))MyMatMult_Poisson);
    MatSetFromOptions(A);  /*must be called*/
  }

  // Create the vectors
  VecCreate(PETSC_COMM_WORLD, &globX);
  VecSetSizes(globX, dim,  PETSC_DECIDE);
  VecSetFromOptions(globX);
  VecDuplicate(globX, &globB);

  // Create the Krylov subspace solver
  KSPCreate(PETSC_COMM_WORLD, &ksp);
  KSPSetType(ksp, KSPPGMRES);  // Pipelined GMRES
  //KSPSetType(ksp, KSPCG);  // Pipelined GMRES

  KSPSetInitialGuessNonzero(ksp,PETSC_TRUE);
  KSPSetOperators(ksp, A, A);
  KSPSetComputeInitialGuess(ksp, InitialGuess ,&globX);
  
  // Preconditioner
  //KSPGetPC(ksp, &pc);
  //PCSetType(pc, PCGASM);
  //PCSetType(pc, PCGASM);
  
  
  // Tolerance and number of iterations
  KSPSetTolerances(ksp,tolRel, tolAbs, 10000, iter_max);

  KSPSetFromOptions(ksp);
  KSPSetUp(ksp);

  //finish the assemble of A and globX
  MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd  (A, MAT_FINAL_ASSEMBLY);

  VecAssemblyBegin(globX);
  VecAssemblyEnd  (globX);
}

PetscSolver::~PetscSolver()
{
  VecDestroy(&globX);
  VecDestroy(&globB);
  MatDestroy(&A);
  KSPDestroy(&ksp);
  PetscFinalize();
}

void PetscSolver::solveE()
{
  double *d_b;
  VecGetArray(globB, &d_b);
  if (type == MAXWELL) {
    ctx.EMf->MaxwellSource(d_b, ctx.grid, ctx.vct, ctx.col);
  } else {
    if (ctx.EMf->getPCnonzero() == false) return;
    ctx.EMf->PoissonSource(d_b, ctx.grid, ctx.vct, ctx.col);
  }
  VecRestoreArray(globB, &d_b);

  /*finish the assemble of X and B, no modification allowed*/
  VecAssemblyBegin(globB);
  VecAssemblyEnd  (globB);

  if (type == MAXWELL) {
    ctx.EMf->startEcalc(ctx.vct, ctx.col, ctx.grid);
  } else if (type == POISSON) {
    ctx.EMf->startPoissonCorrection(ctx.vct, ctx.col, ctx.grid); 
  }

  KSPSolve(ksp,globB,globX);
  PetscInt iter;
  PetscScalar residual;
  KSPView(ksp,PETSC_VIEWER_STDOUT_WORLD);
  KSPGetIterationNumber(ksp,&iter);
  KSPGetResidualNorm(ksp, &residual);
  PetscPrintf(PETSC_COMM_WORLD,"Solver converges at iteration %d with error %10.3e\n"
                              ,iter,residual);
  const double *d_x;
  VecGetArrayRead(globX, &d_x);   // PETSc requries const double array

  if (type == MAXWELL) {
    // Function endEcalc uses double* instead const double*
    // This can be changes, but it requires to change all the functions which uses d_x, and to be
    // compatible with the other solver, also some other functions need to be modified.
    // For now I "cheat" the code by convertion from const double* to double* 
    ctx.EMf->endEcalc((double*)d_x, ctx.vct, ctx.col, ctx.grid); 
  } else if (type == POISSON) {
    ctx.EMf->endPoissonCorrection((double*)d_x, ctx.vct, ctx.col, ctx.grid); 

  }
  VecRestoreArrayRead(globX, &d_x);

  if (iter > iter_max) {
    printf("WARNING !!!!!!!     SOLVER DOES NOT CONVERGE\n");
  }

}


/*****************************/
/*  FUNCTION TO COMPUTE A*x  */
/*****************************/
/* This function does exaclty the same than MaxwellImage(...) from EMfields3D */
PetscErrorCode MyMatMult_Maxwell(Mat A,Vec x,Vec y) 
{
  CtxSolver* ctx;
  MatShellGetContext(A, &ctx);
  

  double *d_y;
  const double *d_x;
  VecGetArray(y, &d_y);
  VecGetArrayRead(x, &d_x);
  // Function endEcalc uses double* instead const double*
  // This can be changes, but it requires to change all the functions which uses d_x, and to be
  // compatible with the other solver, also some other functions need to be modified.
  // For now I "cheat" the code by convertion from const double* to double* 
  ctx->EMf->MaxwellImage(d_y, (double*)d_x, ctx->grid, ctx->vct, ctx->col); 

  VecRestoreArrayRead(x, &d_x);
  VecRestoreArray(y, &d_y);

  return 0;
}

/* This function does exaclty the same than MaxwellPoisson(...) from EMfields3D */
PetscErrorCode MyMatMult_Poisson(Mat A,Vec x,Vec y) 
{
  CtxSolver* ctx;
  MatShellGetContext(A, &ctx);
  

  double *d_y;
  const double *d_x;
  VecGetArray(y, &d_y);
  VecGetArrayRead(x, &d_x);
  // Function endEcalc uses double* instead const double*
  // This can be changes, but it requires to change all the functions which uses d_x, and to be
  // compatible with the other solver, also some other functions need to be modified.
  // For now I "cheat" the code by convertion from const double* to double* 
  ctx->EMf->PoissonImage(d_y, (double*)d_x, ctx->grid, ctx->vct, ctx->col); 

  VecRestoreArrayRead(x, &d_x);
  VecRestoreArray(y, &d_y);

  return 0;
}
PetscErrorCode InitialGuess(KSP ksp ,Vec b ,void* ctx) {

  Vec* c = (Vec*) ctx;
  VecCopy(*c, b);
  

}
#endif
