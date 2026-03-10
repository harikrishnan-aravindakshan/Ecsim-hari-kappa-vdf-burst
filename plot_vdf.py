#!/usr/bin/env python3
"""
Velocity Distribution Function (VDF) Visualization for ECsim Particle Data

This script reads particle data from ECsim HDF5 output files and creates
velocity distribution function plots for different species.

Usage:
    python plot_vdf.py <particle_file.h5> [options]

Options:
    --species <int>     : Species number to plot (default: 0 for electrons)
    --component <str>   : Velocity component ('vx', 'vy', 'vz', '2d', '3d')
    --nbins <int>       : Number of bins for histogram (default: 50)
    --output <str>      : Output filename (default: vdf_plot.png)

Examples:
    # Plot 1D VDF for vx component of species 0 (electrons)
    python plot_vdf.py data_vdf_test/DoubleHarris-Particles_000001.h5 --species 0 --component vx

    # Plot 2D VDF (vx vs vy) for species 1 (protons)
    python plot_vdf.py data_vdf_test/DoubleHarris-Particles_000001.h5 --species 1 --component 2d
"""

import sys
import argparse
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm
from mpl_toolkits.mplot3d import Axes3D

# Try to import h5py, if not available use synthetic data for demonstration
try:
    import h5py
    H5PY_AVAILABLE = True
except ImportError:
    H5PY_AVAILABLE = False
    print("Warning: h5py not available. Using synthetic data for demonstration.")


def generate_synthetic_maxwellian(n_particles=100000, vth=0.045, v_drift=0.0):
    """
    Generate synthetic particle data with Maxwellian distribution

    Parameters:
    -----------
    n_particles : int
        Number of particles to generate
    vth : float
        Thermal velocity
    v_drift : float
        Drift velocity

    Returns:
    --------
    vx, vy, vz : numpy arrays
        Velocity components
    """
    print(f"Generating {n_particles} synthetic particles...")
    print(f"  Thermal velocity: {vth}")
    print(f"  Drift velocity: {v_drift}")

    vx = np.random.normal(v_drift, vth, n_particles)
    vy = np.random.normal(0.0, vth, n_particles)
    vz = np.random.normal(0.0, vth, n_particles)

    return vx, vy, vz


def read_particle_data_h5(filename, species=0):
    """
    Read particle data from ECsim HDF5 output file

    Parameters:
    -----------
    filename : str
        Path to HDF5 particle file
    species : int
        Species number to read

    Returns:
    --------
    vx, vy, vz : numpy arrays
        Velocity components
    """
    print(f"Reading particle data from: {filename}")
    print(f"  Species: {species}")

    with h5py.File(filename, 'r') as f:
        # ECsim typically stores particle data in datasets like:
        # /species_<N>/particles/vx, vy, vz
        # or /vx_<N>, /vy_<N>, /vz_<N>
        # Try different possible dataset names

        dataset_patterns = [
            f"/species_{species}/particles/vx",
            f"/species_{species}/particles/vy",
            f"/species_{species}/particles/vz",
            f"/vx_{species}",
            f"/vy_{species}",
            f"/vz_{species}",
            f"/particles{species}/vx",
            f"/particles{species}/vy",
            f"/particles{species}/vz",
        ]

        # Try to find the velocity datasets
        vx_data, vy_data, vz_data = None, None, None

        # List all datasets in file
        print("\nAvailable datasets in file:")
        def print_attrs(name, obj):
            if isinstance(obj, h5py.Dataset):
                print(f"  {name}: shape={obj.shape}, dtype={obj.dtype}")
        f.visititems(print_attrs)

        # Try to read velocity data
        for i in range(0, len(dataset_patterns), 3):
            try:
                vx_data = f[dataset_patterns[i]][:]
                vy_data = f[dataset_patterns[i+1]][:]
                vz_data = f[dataset_patterns[i+2]][:]
                print(f"\nSuccessfully read velocity data from pattern {i//3}")
                break
            except KeyError:
                continue

        if vx_data is None:
            raise ValueError("Could not find velocity datasets in HDF5 file. "
                           "Please check the file structure.")

        print(f"  Number of particles: {len(vx_data)}")

        return vx_data, vy_data, vz_data


def plot_vdf_1d(velocities, component_name, nbins=50, output='vdf_1d.png',
                vth=None, v_drift=None):
    """
    Plot 1D velocity distribution function

    Parameters:
    -----------
    velocities : numpy array
        Velocity component data
    component_name : str
        Name of velocity component ('vx', 'vy', 'vz')
    nbins : int
        Number of histogram bins
    output : str
        Output filename
    vth : float, optional
        Thermal velocity for theoretical curve
    v_drift : float, optional
        Drift velocity for theoretical curve
    """
    fig, ax = plt.subplots(figsize=(10, 6))

    # Create histogram
    counts, bins, _ = ax.hist(velocities, bins=nbins, density=True,
                               alpha=0.7, color='blue', edgecolor='black',
                               label='Simulation data')

    # If thermal velocity is provided, overlay theoretical Maxwellian
    if vth is not None:
        v_drift = v_drift if v_drift is not None else 0.0
        v_range = np.linspace(bins[0], bins[-1], 200)
        maxwellian = (1/(vth * np.sqrt(2*np.pi))) * \
                     np.exp(-0.5 * ((v_range - v_drift)/vth)**2)
        ax.plot(v_range, maxwellian, 'r--', linewidth=2,
                label=f'Maxwellian (vth={vth:.4f})')

    # Calculate statistics
    mean_v = np.mean(velocities)
    std_v = np.std(velocities)

    ax.set_xlabel(f'{component_name} (normalized units)', fontsize=12)
    ax.set_ylabel('Probability Density', fontsize=12)
    ax.set_title(f'1D Velocity Distribution Function - {component_name}\n' +
                 f'Mean: {mean_v:.4f}, Std: {std_v:.4f}', fontsize=14)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(output, dpi=300, bbox_inches='tight')
    print(f"\n1D VDF plot saved to: {output}")
    plt.close()


def plot_vdf_2d(vx, vy, nbins=50, output='vdf_2d.png'):
    """
    Plot 2D velocity distribution function (vx vs vy)

    Parameters:
    -----------
    vx, vy : numpy arrays
        Velocity components
    nbins : int
        Number of histogram bins in each direction
    output : str
        Output filename
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6))

    # 2D histogram as heatmap
    H, xedges, yedges = np.histogram2d(vx, vy, bins=nbins, density=True)
    X, Y = np.meshgrid(xedges[:-1], yedges[:-1])

    im1 = ax1.pcolormesh(X, Y, H.T, cmap='viridis', shading='auto')
    ax1.set_xlabel('vx (normalized units)', fontsize=12)
    ax1.set_ylabel('vy (normalized units)', fontsize=12)
    ax1.set_title('2D VDF: vx-vy plane (heatmap)', fontsize=14)
    ax1.set_aspect('equal')
    plt.colorbar(im1, ax=ax1, label='Probability Density')

    # Contour plot
    levels = np.linspace(H.min(), H.max(), 10)
    ax2.contourf(X, Y, H.T, levels=levels, cmap='viridis')
    ax2.contour(X, Y, H.T, levels=levels, colors='white', alpha=0.3, linewidths=0.5)
    ax2.set_xlabel('vx (normalized units)', fontsize=12)
    ax2.set_ylabel('vy (normalized units)', fontsize=12)
    ax2.set_title('2D VDF: vx-vy plane (contours)', fontsize=14)
    ax2.set_aspect('equal')

    plt.tight_layout()
    plt.savefig(output, dpi=300, bbox_inches='tight')
    print(f"\n2D VDF plot saved to: {output}")
    plt.close()


def plot_vdf_3d(vx, vy, vz, nbins=20, output='vdf_3d.png'):
    """
    Plot 3D velocity distribution function

    Parameters:
    -----------
    vx, vy, vz : numpy arrays
        Velocity components
    nbins : int
        Number of histogram bins in each direction
    output : str
        Output filename
    """
    fig = plt.figure(figsize=(14, 10))

    # 3D scatter plot (sampled for performance)
    ax1 = fig.add_subplot(221, projection='3d')
    n_sample = min(5000, len(vx))  # Limit number of points for performance
    sample_idx = np.random.choice(len(vx), n_sample, replace=False)

    v_mag = np.sqrt(vx[sample_idx]**2 + vy[sample_idx]**2 + vz[sample_idx]**2)
    scatter = ax1.scatter(vx[sample_idx], vy[sample_idx], vz[sample_idx],
                          c=v_mag, cmap='viridis', alpha=0.3, s=1)
    ax1.set_xlabel('vx', fontsize=10)
    ax1.set_ylabel('vy', fontsize=10)
    ax1.set_zlabel('vz', fontsize=10)
    ax1.set_title('3D Velocity Space\n(sampled points)', fontsize=12)
    plt.colorbar(scatter, ax=ax1, label='|v|', shrink=0.5)

    # Projections on 2D planes
    ax2 = fig.add_subplot(222)
    ax2.hexbin(vx, vy, gridsize=nbins, cmap='viridis', mincnt=1)
    ax2.set_xlabel('vx', fontsize=10)
    ax2.set_ylabel('vy', fontsize=10)
    ax2.set_title('Projection: vx-vy plane', fontsize=12)
    ax2.set_aspect('equal')

    ax3 = fig.add_subplot(223)
    ax3.hexbin(vx, vz, gridsize=nbins, cmap='viridis', mincnt=1)
    ax3.set_xlabel('vx', fontsize=10)
    ax3.set_ylabel('vz', fontsize=10)
    ax3.set_title('Projection: vx-vz plane', fontsize=12)
    ax3.set_aspect('equal')

    ax4 = fig.add_subplot(224)
    ax4.hexbin(vy, vz, gridsize=nbins, cmap='viridis', mincnt=1)
    ax4.set_xlabel('vy', fontsize=10)
    ax4.set_ylabel('vz', fontsize=10)
    ax4.set_title('Projection: vy-vz plane', fontsize=12)
    ax4.set_aspect('equal')

    plt.tight_layout()
    plt.savefig(output, dpi=300, bbox_inches='tight')
    print(f"\n3D VDF plot saved to: {output}")
    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description='Plot Velocity Distribution Functions from ECsim particle data',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__)

    parser.add_argument('filename', nargs='?', default=None,
                       help='HDF5 particle data file')
    parser.add_argument('--species', type=int, default=0,
                       help='Species number (default: 0)')
    parser.add_argument('--component', choices=['vx', 'vy', 'vz', '2d', '3d', 'all'],
                       default='all', help='Velocity component to plot (default: all)')
    parser.add_argument('--nbins', type=int, default=50,
                       help='Number of histogram bins (default: 50)')
    parser.add_argument('--output', type=str, default='vdf',
                       help='Output filename prefix (default: vdf)')
    parser.add_argument('--synthetic', action='store_true',
                       help='Use synthetic data for testing')
    parser.add_argument('--n-particles', type=int, default=100000,
                       help='Number of synthetic particles (default: 100000)')
    parser.add_argument('--vth', type=float, default=0.045,
                       help='Thermal velocity for synthetic data (default: 0.045)')

    args = parser.parse_args()

    # Read or generate particle data
    if args.synthetic or args.filename is None or not H5PY_AVAILABLE:
        if args.filename and not H5PY_AVAILABLE:
            print("Note: h5py not available, using synthetic data instead")
        vx, vy, vz = generate_synthetic_maxwellian(args.n_particles, args.vth)
        vth_actual = args.vth
        v_drift = 0.0
    else:
        try:
            vx, vy, vz = read_particle_data_h5(args.filename, args.species)
            vth_actual = np.std(vx)  # Estimate from data
            v_drift = np.mean(vx)
        except Exception as e:
            print(f"Error reading HDF5 file: {e}")
            print("Falling back to synthetic data...")
            vx, vy, vz = generate_synthetic_maxwellian(args.n_particles, args.vth)
            vth_actual = args.vth
            v_drift = 0.0

    # Print statistics
    print("\n" + "="*60)
    print("VELOCITY STATISTICS")
    print("="*60)
    print(f"Number of particles: {len(vx)}")
    print(f"\nvx: mean={np.mean(vx):.6f}, std={np.std(vx):.6f}")
    print(f"vy: mean={np.mean(vy):.6f}, std={np.std(vy):.6f}")
    print(f"vz: mean={np.mean(vz):.6f}, std={np.std(vz):.6f}")
    print(f"\nTotal |v|: mean={np.mean(np.sqrt(vx**2+vy**2+vz**2)):.6f}")
    print("="*60)

    # Generate plots
    if args.component in ['vx', 'all']:
        plot_vdf_1d(vx, 'vx', args.nbins, f'{args.output}_vx.png',
                    vth=vth_actual, v_drift=v_drift)

    if args.component in ['vy', 'all']:
        plot_vdf_1d(vy, 'vy', args.nbins, f'{args.output}_vy.png',
                    vth=vth_actual)

    if args.component in ['vz', 'all']:
        plot_vdf_1d(vz, 'vz', args.nbins, f'{args.output}_vz.png',
                    vth=vth_actual)

    if args.component in ['2d', 'all']:
        plot_vdf_2d(vx, vy, args.nbins, f'{args.output}_2d.png')

    if args.component in ['3d', 'all']:
        plot_vdf_3d(vx, vy, vz, min(args.nbins//2, 30), f'{args.output}_3d.png')

    print("\n" + "="*60)
    print("VDF VISUALIZATION COMPLETE")
    print("="*60)


if __name__ == '__main__':
    main()
