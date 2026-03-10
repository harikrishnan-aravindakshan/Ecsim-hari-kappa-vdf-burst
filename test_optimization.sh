#!/bin/bash
# Test script to verify particle optimization implementation

echo "========================================================="
echo "  Testing ECsim Particle Optimization Implementation"
echo "========================================================="

# Create necessary output directories
mkdir -p /Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/Low-Resolution-Simulation_Ecsim/OutputFiles-Kevin/Reproducing-Kevins-results/run-standard
mkdir -p /Users/harikrishnanaravindakshan/Documents/Post-Doc-Work-Bochum/Low-Resolution-Simulation_Ecsim/OutputFiles-Kevin/Reproducing-Kevins-results/run-2

# Limit the number of cycles for testing
sed -i.bak 's/ncycles = [0-9]*/ncycles = 10/' DH6-maxwell-standard.inp
sed -i.bak 's/ncycles = [0-9]*/ncycles = 10/' DH6-maxwell-initial.inp

echo "Running standard implementation (non-optimized)..."
/usr/bin/time -l mpiexec -n 4 ./ECsim DH6-maxwell-standard.inp

echo "Running optimized implementation..."
/usr/bin/time -l mpiexec -n 4 ./ECsim DH6-maxwell-initial.inp

echo "========================================================="
echo "Test completed. Compare the memory usage and runtime."
echo "The optimized version should use significantly less memory."
echo "Check the console outputs for 'Created X particles with...' messages."
echo "========================================================="