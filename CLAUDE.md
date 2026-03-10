# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

ECsim is a 3D Particle-in-Cell (PIC) simulation code implementing the Energy Conserving Semi-Implicit Method. It inherits from iPic3D the scheme for particle and field communications, output operations, and grid management. The code simulates plasma physics phenomena, particularly magnetic reconnection scenarios like the Double Harris sheet configuration.

## Build System

### Building the Code

```bash
cd build
cmake ..
ccmake ..  # Optional: Configure build options
make
```

This creates the `ECsim` executable in the build directory.

### CMake Build Options

- `PROFILING`: Enable detailed timing measurements (add `-D__PROFILING__`)
- `TEST_JDOTE`: Verify current conservation between particles and fields (add `-D__JDOTE_TEST__`)
- `CHARGE_FROM_CURRENT`: Compute charge density from continuity equation (add `-D_CHARGE_FROM_CURRENT_`)
- `SAME_CHARGE`: Assume uniform particle charge (add `-D_WITH_SAME_CHARGE_`)
- `IPIC_TESTS`: Enable code test suite

### Dependencies

Required:
- HDF5 library (parallel, with HL component)
- MPI (MPICH or OpenMPI)
- H5hut library (for particle I/O)
- PETSc (optional, for solvers)

## Running Simulations

### Basic Execution

```bash
# Local run with 4 processes
mpirun -n 4 ./ECsim <input_file.inp>

# Example with input file
mpirun -n 4 ./ECsim inputfiles/DH.inp
```

### Automated Parameter Sweep

Use `run.py` for automated parameter studies:
- Modifies input files for different parameter values (e.g., kappa values)
- Runs simulations sequentially with MPI
- Logs progress and parameters for each run
- Supports resuming interrupted parameter sweeps

## Code Architecture

### Main Simulation Loop (ECsim.cpp)

The core simulation follows this cycle structure:

1. **Initialization** (`KCode.Init`): Set up MPI, load parameters, initialize fields/particles
2. **Main Loop** (cycles 1 to N):
   - `GatherMoments`: Collect particle moments (charge, current densities)
   - `CalculateField`: Solve Maxwell's equations for E and B fields
   - `ParticlesMover`: Update particle positions and velocities
   - `WriteOutput/WriteVirtual/WriteConserved/WriteRestart`: Generate output files

### Key Classes and Components

**c_Solver** (include/ECsim.h, main/ECsimlib.cpp):
- Main simulation orchestrator
- Contains pointers to all subsystems: MPI, grid, fields, particles
- Methods: `Init`, `GatherMoments`, `CalculateField`, `ParticlesMover`, `WriteOutput`, etc.

**Particles3D** (particles/):
- Particle position, velocity, and species management
- Particle interpolation and charge/current deposition
- Communication between MPI processes (Particles3Dcomm.cpp)

**EMfields3D** (fields/):
- Electromagnetic field data structures
- Field solvers and boundary conditions
- Field interpolation to particle positions

**Grid3DCU** (grids/):
- Spatial grid management in 3D Cartesian/cylindrical coordinates
- Cell indexing and ghost cell handling

**VCtopology3D** (communication/):
- Virtual Cartesian MPI topology for domain decomposition
- Process neighbor communication patterns

**Collective** (include/Collective.h):
- Central repository for simulation parameters read from input file
- Provides getter methods for all configuration values

**PetscSolver** (solvers/):
- Interface to PETSc linear solvers for field equations
- Used for both Maxwell and Poisson solvers when compiled with PETSc

### Communication Strategy

The code uses MPI domain decomposition:
- 3D Cartesian process topology (XLEN x YLEN x ZLEN processes)
- Ghost cell exchanges for field data at subdomain boundaries
- Particle migration between processes when crossing boundaries
- Com*.cpp files handle specific communication patterns (fields, particles, interpolation)

## Restart Functionality

### Saving Restart Files

Set in input file:
```
restart_status = 0          # 0=new simulation, 1=restart new files, 2=restart append
restart_cycle = 4000        # Save restart files every N cycles
RestartDirName = <path>
```

### Restarting Simulations

To restart from saved state:
```
restart_status = 2
SolInit = yes
FieldsInit = <path>/DoubleHarris-Fields_XXXXXX.h5
PartInit = File
```

Replace XXXXXX with the cycle number of the latest field file.

## Input File Structure

Input files (.inp) use key-value format. Key sections:

**I/O Configuration:**
- `SaveDirName`, `RestartDirName`: Output directories
- `WriteMethod`: Output format (h5hut or default)
- `Case`: Simulation scenario (DoubleHarris, GEM, etc.)

**Time Parameters:**
- `dt`: Time step
- `ncycles`: Number of simulation cycles
- `th`: Decentering parameter (0-1, typically 1.0 for implicit)
- `c`: Speed of light (normalized to 1)

**Grid Parameters:**
- `nxc`, `nyc`, `nzc`: Number of cells in each direction
- `Lx`, `Ly`, `Lz`: Domain size (in ion skin depths)
- `npcelx`, `npcely`, `npcelz`: Number of particles per cell per species

**Field Parameters:**
- `B0x`, `B0y`, `B0z`: Background magnetic field
- `delta`: Current sheet half-thickness

**Species Parameters:**
- Per-species arrays for charge-to-mass ratio (`qom`), thermal velocities (`uth`, `vth`, `wth`), drift velocities, etc.

## Units and Normalization

All quantities normalized to ion plasma parameters:
- **Length**: Ion skin depth (d_i)
- **Time**: Inverse ion plasma frequency (1/f_p,i)
- **Velocity**: Speed of light c = 1
- **Mass**: Ion mass m_i = 1
- **Charge**: Elementary charge e = 1
- **Magnetic field**: Alfvén speed v_A = B_0

## Postprocessing Tools

**Python scripts** (postprocessing_tools/python/):
- `h5tovtr.py`, `h5tovtr_v2.py`: Convert HDF5 to VTK format for visualization
- `createXdmf.py`: Generate XDMF files for Paraview
- `k_spectrum.py`, `wk_spectrum.py`: Compute spatial/temporal spectra
- `trackPart.py`: Track individual particle trajectories
- `proc2vtr.py`: Process field data to VTR format

**C++ tools** (postprocessing_tools/c++/):
- FFT analysis of 2D slices
- Virtual satellite data readers
- XDMF converters

## Testing

Test particle functionality:
```bash
./test_particles
```

Test with specific input:
```bash
mpirun -n 4 ./ECsim two-stream-BGK-relativisitc.inp
```
