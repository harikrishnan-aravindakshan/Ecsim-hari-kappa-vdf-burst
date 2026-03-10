#ifndef KAPPA_HARRIS_SOLVER_H
#define KAPPA_HARRIS_SOLVER_H

#include <vector>

/**
 * Class that solves the Harris sheet equilibrium with Kappa distribution
 * For physically valid solutions, κ > 2 is required
 */
class KappaHarrisSolver {
public:
    /**
     * Constructor - initializes the solver and computes the solution
     * @param kappa       The kappa parameter (must be > 2)
     * @param numPoints   Number of points in the numerical solution (default: 1000)
     * @param zMax        Maximum z value for the solution domain (default: 20.0)
     */
    KappaHarrisSolver(double kappa, int numPoints = 100000, double zMax = 100.0);
    
    /**
     * Get interpolated vector potential at position Z
     * @param z   Position coordinate
     * @return    Vector potential at position z
     */
    double getVectorPotential(double z);
    
    /**
     * Get interpolated magnetic field at position Z
     * @param z   Position coordinate
     * @return    Magnetic field at position z
     */
    double getMagneticField(double z);

    /**
     * Get the asymptotic magnetic field value Y'(∞).
     * For Maxwellian (kappa→∞) this is 1.0; for finite kappa it is > 1.
     * Used to normalize the B profile so that B_far = B0x.
     * @return    Asymptotic magnetic field (Y' at z=zMax)
     */
    double getAsymptoticB();
    
    /**
     * Get interpolated density at position Z
     * @param z   Position coordinate
     * @param n0  Reference density at z=0
     * @return    Density at position z
     */
    double getDensity(double z, double n0);
    
    /**
     * Get interpolated temperature at position Z
     * @param z   Position coordinate
     * @param T0  Reference temperature at z=0
     * @return    Temperature at position z
     */
    double getTemperature(double z, double T0);
    
    /**
     * Build a periodic solution by extending the solution
     * @param halfLength  Half length of the domain
     */
    void buildPeriodicSolution(double halfLength);
    
    /**
     * Map Y coordinate to Z coordinate in the Harris sheet
     * @param y           Y coordinate in simulation
     * @param Ly          Total length in y direction
     * @param delta_kappa Scale length parameter
     * @return            Z coordinate for Harris solution
     */
    double mapYtoZ(double y, double Ly, double delta_kappa);

private:
    // Kappa parameter
    double kappa;
    
    // Number of points in the numerical solution
    int numPoints;
    
    // Maximum z value
    double zMax;
    
    // Step size
    double dz;
    
    // Arrays for the numerical solution
    std::vector<double> zGrid;     // Spatial grid
    std::vector<double> y;         // Vector potential
    std::vector<double> yPrime;    // Derivative of vector potential (magnetic field)
    std::vector<double> density;   // Normalized density
    
    /**
     * Solve the ODE system using RK4
     */
    void solveODE();
    
    /**
     * Single RK4 step for the ODE system
     * @param u  Current value of the vector potential
     * @param v  Current value of the derivative (magnetic field)
     * @param z  Current position
     * @param h  Step size
     */
    void rungeKutta4Step(double &u, double &v, double z, double h);
    
    /**
     * ODE function: d²Y/dZ² = (1 + 2Y/κ)^(-κ+0.5)
     * @param z       Position
     * @param y       Vector potential
     * @param yPrime  Derivative of vector potential
     * @return        Second derivative
     */
    double odefunc(double z, double y, double yPrime);
    
    /**
     * Linear interpolation helper
     * @param x       Position to interpolate at
     * @param xArray  Array of x positions
     * @param yArray  Array of y values
     * @return        Interpolated value
     */
    double linearInterpolate(double x, const std::vector<double> &xArray,
                           const std::vector<double> &yArray);
};

#endif // KAPPA_HARRIS_SOLVER_H
