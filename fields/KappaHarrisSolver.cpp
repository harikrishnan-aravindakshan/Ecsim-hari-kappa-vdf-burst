#include "../include/KappaHarrisSolver.h"
#include <iostream>
#include <algorithm>
#include <cmath>

/**
 * Constructor - initializes the solver and computes the solution
 */
KappaHarrisSolver::KappaHarrisSolver(double kappa, int numPoints, double zMax) 
    : kappa(kappa), numPoints(numPoints), zMax(zMax) {
    
    // Make sure kappa is valid (must be > 3/2 for the distribution to exist)
    if (kappa <= 1.5) {
        std::cerr << "Warning: Kappa must be > 1.5. Using kappa = 2.0 instead." << std::endl;
        this->kappa = 2.0;
    }
    
    // Solve the ODE
    solveODE();
}

/**
 * Get interpolated vector potential at position Z
 */
double KappaHarrisSolver::getVectorPotential(double z) {
    // Handle negative z values (even function: Y(-z) = Y(z))
    if (z < 0) return getVectorPotential(-z);
    
    // Beyond zMax, use asymptotic value (approximation)
    if (z >= zMax) {
        // For large z, Y(z) approaches z - const
        double lastValue = y[numPoints-1];
        double lastZ = zGrid[numPoints-1];
        return lastValue + yPrime[numPoints-1] * (z - lastZ);
    }
    
    return linearInterpolate(z, zGrid, y);
}

/**
 * Get interpolated magnetic field at position Z
 */
double KappaHarrisSolver::getMagneticField(double z) {
    // Handle negative z values (odd function for dY/dZ)
    if (z < 0) return -getMagneticField(-z);

    // Beyond zMax, use actual asymptotic value from ODE solution
    if (z >= zMax) return yPrime[numPoints-1];

    return linearInterpolate(z, zGrid, yPrime);
}

/**
 * Get the asymptotic magnetic field value Y'(∞)
 */
double KappaHarrisSolver::getAsymptoticB() {
    return yPrime[numPoints-1];
}

/**
 * Get interpolated density at position Z
 */
double KappaHarrisSolver::getDensity(double z, double n0) {
    // Density is an even function
    z = std::abs(z);
    
    // Beyond zMax, use asymptotic value
    if (z >= zMax) return n0 * density[numPoints-1];  // Use last computed density value
    
    return n0 * linearInterpolate(z, zGrid, density);
}

/**
 * Get interpolated temperature at position Z
 */
double KappaHarrisSolver::getTemperature(double z, double T0) {
    // Temperature is an even function
    z = std::abs(z);

    // Beyond zMax, extrapolate Y linearly using asymptotic slope
    if (z >= zMax) {
        double lastY = y[numPoints-1];
        double lastZ = zGrid[numPoints-1];
        double Yz = lastY + yPrime[numPoints-1] * (z - lastZ);
        return T0 * (kappa/(kappa - 1.5)) * (1.0 + 2.0*Yz/kappa);
    }

    // From Hau et al. 2023 Eq.(48): T(z) = T₀·(κ/(κ-3/2))·(1 + 2Y(z)/κ)
    // where Y(z) is the solved vector potential
    double Yz = linearInterpolate(z, zGrid, y);
    return T0 * (kappa/(kappa - 1.5)) * (1.0 + 2.0*Yz/kappa);
}

/**
 * Solve the ODE system using RK4
 */
void KappaHarrisSolver::solveODE() {
    // Initialize arrays
    zGrid.resize(numPoints);
    y.resize(numPoints);
    yPrime.resize(numPoints);
    density.resize(numPoints);
    
    // Step size
    dz = zMax / (numPoints - 1);
    
    // Initial conditions
    double u = 0.0;  // Y(0) = 0
    double v = 0.0;  // Y'(0) = 0
    
    // Populate first point
    zGrid[0] = 0.0;
    y[0] = u;
    yPrime[0] = v;
    density[0] = 1.0;  // Maximum density at center
    
    // Integration loop
    for (int i = 1; i < numPoints; i++) {
        // Advance to next step
        rungeKutta4Step(u, v, zGrid[i-1], dz);
        
        // Save results
        zGrid[i] = zGrid[i-1] + dz;
        y[i] = u;
        yPrime[i] = v;
        
        // Calculate density
        density[i] = pow(1.0 + 2.0*u/kappa, -kappa+0.5);
    }
}

/**
 * Single RK4 step for the ODE system
 */
void KappaHarrisSolver::rungeKutta4Step(double &u, double &v, double z, double h) {
    // k values for u (these are v values)
    double k1_u = v;
    
    // k values for v (these use the ODE function)
    double k1_v = odefunc(z, u, v);
    
    double k2_u = v + 0.5 * h * k1_v;
    double k2_v = odefunc(z + 0.5*h, u + 0.5*h*k1_u, v + 0.5*h*k1_v);
    
    double k3_u = v + 0.5 * h * k2_v;
    double k3_v = odefunc(z + 0.5*h, u + 0.5*h*k2_u, v + 0.5*h*k2_v);
    
    double k4_u = v + h * k3_v;
    double k4_v = odefunc(z + h, u + h*k3_u, v + h*k3_v);
    
    // Update u and v
    u += (h/6.0) * (k1_u + 2*k2_u + 2*k3_u + k4_u);
    v += (h/6.0) * (k1_v + 2*k2_v + 2*k3_v + k4_v);
}

/**
 * ODE function: d²Y/dZ² = (1 + 2Y/κ)^(-κ+0.5)
 */
double KappaHarrisSolver::odefunc(double z, double y, double yPrime) {
    // Calculate (1 + 2y/κ)^(-κ+0.5)
    return pow(1.0 + 2.0*y/kappa, -kappa+0.5);
}

/**
 * Linear interpolation helper
 */
double KappaHarrisSolver::linearInterpolate(double x, const std::vector<double> &xArray, 
                                          const std::vector<double> &yArray) {
    // Find position in array
    auto it = std::lower_bound(xArray.begin(), xArray.end(), x);
    
    // Handle out of bounds
    if (it == xArray.begin()) return yArray.front();
    if (it == xArray.end()) return yArray.back();
    
    // Get indices and weights for interpolation
    int i1 = std::distance(xArray.begin(), it) - 1;
    int i2 = i1 + 1;
    
    double x1 = xArray[i1];
    double x2 = xArray[i2];
    double y1 = yArray[i1];
    double y2 = yArray[i2];
    
    // Linear interpolation
    return y1 + (x - x1) * (y2 - y1) / (x2 - x1);
}

/**
 * Build a periodic solution by extending the solution
 */
void KappaHarrisSolver::buildPeriodicSolution(double halfLength) {
    // Implementation for creating a periodic solution in the domain
    // This would typically mirror the solution over the domain boundaries
    // For now, this is a placeholder implementation
    
    // Just using the already solved ODE for now
    // In a full implementation, this would extend the solution to be periodic
    // with the given halfLength parameter
}

/**
 * Map Y coordinate to Z coordinate in the Harris sheet
 */
double KappaHarrisSolver::mapYtoZ(double y, double Ly, double delta_kappa) {
    // Map from simulation y coordinate to Harris sheet z coordinate
    // In the Harris sheet model, we need to convert from the simulation
    // coordinate system to the Harris sheet coordinate system
    
    // Assuming a mapping where y=0 (middle of the box) corresponds to z=0 (center of current sheet)
    // and the scaling is determined by delta_kappa
    return (y - 0.5*Ly) / delta_kappa;
}