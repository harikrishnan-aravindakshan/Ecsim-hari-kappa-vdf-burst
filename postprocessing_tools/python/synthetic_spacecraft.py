"""
Synthetic Spacecraft Trajectories through ECsim Simulations
============================================================

Generates virtual MMS-like spacecraft trajectories through ECsim simulation
output to produce testable predictions for MMS observations of growth-phase
thinning and reconnection onset.

Features:
  - MMS tetrahedral formation (4 spacecraft with configurable separation)
  - Linear, dawn-dusk sweeping, or custom trajectory paths
  - Trilinear interpolation of fields at spacecraft positions
  - Multi-spacecraft analysis: curlometer (J = curl B / mu_0),
    gradient calculations, timing analysis
  - Output in MMS-comparable format (time series per spacecraft)

Usage:
  python synthetic_spacecraft.py --results /path/to/simulation/data \
                                  --trajectory crossing \
                                  --separation 0.5

Author: Hari Krishna Naravindakshan
"""

import numpy as np
import h5py
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import os
import sys
import argparse
from scipy.interpolate import RegularGridInterpolator

# Add parent directory for readhdf import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from readhdf import DataSet, DataSetH5hut


class SpacecraftFormation:
    """
    Defines a tetrahedral spacecraft formation (like MMS).
    4 spacecraft maintaining a tetrahedron with configurable separation.
    """

    def __init__(self, separation=0.5, quality_factor=1.0):
        """
        Parameters
        ----------
        separation : float
            Inter-spacecraft separation in simulation units (d_i).
        quality_factor : float
            1.0 = regular tetrahedron, <1.0 = elongated.
        """
        self.separation = separation
        self.quality_factor = quality_factor
        self._build_tetrahedron()

    def _build_tetrahedron(self):
        """Build a regular tetrahedron centered at origin."""
        s = self.separation
        # Regular tetrahedron vertices centered at origin
        self.offsets = np.array([
            [ 1.0,  1.0,  1.0],
            [ 1.0, -1.0, -1.0],
            [-1.0,  1.0, -1.0],
            [-1.0, -1.0,  1.0],
        ]) * s / (2.0 * np.sqrt(3.0))

        # Apply quality factor (elongate in z if < 1)
        self.offsets[:, 2] *= self.quality_factor

    def get_positions(self, center):
        """
        Get 4 spacecraft positions given the formation center.

        Parameters
        ----------
        center : array_like, shape (3,)
            Center of the tetrahedron [x, y, z].

        Returns
        -------
        positions : ndarray, shape (4, 3)
            Positions of the 4 spacecraft.
        """
        return np.array(center) + self.offsets

    def get_quality(self, positions=None):
        """
        Compute the tetrahedron quality factor Q_T.
        Q_T = 1 for regular tetrahedron, 0 for degenerate.
        Based on Robert et al. (1998).
        """
        if positions is None:
            positions = self.offsets

        # Compute all 6 edge lengths
        edges = []
        for i in range(4):
            for j in range(i + 1, 4):
                edges.append(np.linalg.norm(positions[i] - positions[j]))
        edges = np.array(edges)

        # Quality = ratio of actual volume to ideal volume
        # For a regular tetrahedron: V = L^3 / (6*sqrt(2))
        L_rms = np.sqrt(np.mean(edges**2))
        V_ideal = L_rms**3 / (6.0 * np.sqrt(2.0))

        # Actual volume from vertices
        v01 = positions[1] - positions[0]
        v02 = positions[2] - positions[0]
        v03 = positions[3] - positions[0]
        V_actual = abs(np.dot(v01, np.cross(v02, v03))) / 6.0

        if V_ideal > 0:
            return V_actual / V_ideal
        return 0.0


class TrajectoryGenerator:
    """
    Generates spacecraft trajectories through the simulation domain.
    """

    def __init__(self, Lx, Ly, Lz):
        self.Lx = Lx
        self.Ly = Ly
        self.Lz = Lz

    def current_sheet_crossing(self, y_cs, x_range=None, velocity=None,
                               n_points=100, angle=0.0):
        """
        Generate a trajectory that crosses the current sheet (Harris sheet
        is along y-direction in ECsim Double Harris setup).

        Parameters
        ----------
        y_cs : float
            Y-position of the current sheet center.
        x_range : tuple, optional
            (x_start, x_end) for the trajectory. Default: full domain.
        velocity : float, optional
            Spacecraft velocity in simulation units per timestep.
        n_points : int
            Number of points along trajectory.
        angle : float
            Angle of approach to the current sheet (radians).
            0 = perpendicular crossing (north-south), pi/4 = 45 degree.

        Returns
        -------
        trajectory : ndarray, shape (n_points, 3)
            Spacecraft center positions at each time step.
        """
        if x_range is None:
            x_range = (0.2 * self.Lx, 0.8 * self.Lx)

        # Path goes from one side of current sheet to the other
        y_start = y_cs - 5.0  # 5 d_i below current sheet
        y_end = y_cs + 5.0    # 5 d_i above current sheet

        t = np.linspace(0, 1, n_points)

        x = x_range[0] + (x_range[1] - x_range[0]) * t * np.cos(angle)
        y = y_start + (y_end - y_start) * t
        z = np.ones(n_points) * self.Lz / 2.0

        return np.column_stack([x, y, z])

    def dawn_dusk_sweep(self, y_pos, n_points=100):
        """
        Dawn-to-dusk sweep at a fixed distance from current sheet.
        Useful for observing growth-phase thinning along the sheet.

        Parameters
        ----------
        y_pos : float
            Y-position (distance from current sheet).
        n_points : int
            Number of trajectory points.

        Returns
        -------
        trajectory : ndarray, shape (n_points, 3)
        """
        t = np.linspace(0, 1, n_points)
        x = 0.1 * self.Lx + 0.8 * self.Lx * t
        y = np.ones(n_points) * y_pos
        z = np.ones(n_points) * self.Lz / 2.0
        return np.column_stack([x, y, z])

    def orbit(self, center, radius, n_orbits=1, n_points=200,
              inclination=0.0):
        """
        Elliptical/circular orbit around a point (e.g., X-line).

        Parameters
        ----------
        center : array_like, shape (3,)
            Center of the orbit.
        radius : float
            Orbital radius in simulation units.
        n_orbits : int
            Number of complete orbits.
        n_points : int
            Total number of trajectory points.
        inclination : float
            Inclination angle in radians (0 = in x-y plane).

        Returns
        -------
        trajectory : ndarray, shape (n_points, 3)
        """
        theta = np.linspace(0, 2 * np.pi * n_orbits, n_points)
        x = center[0] + radius * np.cos(theta)
        y = center[1] + radius * np.sin(theta) * np.cos(inclination)
        z = center[2] + radius * np.sin(theta) * np.sin(inclination)
        return np.column_stack([x, y, z])

    def custom(self, waypoints, n_points=100):
        """
        Trajectory through user-specified waypoints (spline interpolation).

        Parameters
        ----------
        waypoints : ndarray, shape (N, 3)
            Waypoints [x, y, z] for the trajectory.
        n_points : int
            Number of output points.

        Returns
        -------
        trajectory : ndarray, shape (n_points, 3)
        """
        from scipy.interpolate import CubicSpline
        waypoints = np.array(waypoints)
        t_wp = np.linspace(0, 1, len(waypoints))
        t_out = np.linspace(0, 1, n_points)
        cs = CubicSpline(t_wp, waypoints)
        return cs(t_out)


class SyntheticSpacecraft:
    """
    Main class: flies virtual spacecraft through ECsim simulation output
    and records field/moment data along their trajectories.
    """

    def __init__(self, results_dir, file_format='h5hut', sim_name=None):
        """
        Parameters
        ----------
        results_dir : str
            Path to simulation output directory.
        file_format : str
            'h5hut' or 'hdf5' (proc-based output).
        sim_name : str, optional
            Simulation name (for h5hut format). If None, auto-detected.
        """
        self.results_dir = results_dir
        self.file_format = file_format

        if file_format == 'h5hut':
            if sim_name is None:
                sim_name = self._detect_sim_name()
            self.dataset = DataSetH5hut(results_dir, sim_name)
            self._read_settings_h5hut()
        else:
            self.dataset = DataSet(results_dir)
            self.Lx = self.dataset.Lx
            self.Ly = self.dataset.Ly
            self.Lz = self.dataset.Lz
            self.Nxn = self.dataset.Nxn
            self.Nyn = self.dataset.Nyn
            self.Nzn = self.dataset.Nzn

        # Build coordinate grids for interpolation
        self.x_grid = np.linspace(0, self.Lx, int(self.Nxn))
        self.y_grid = np.linspace(0, self.Ly, int(self.Nyn))
        self.z_grid = np.linspace(0, self.Lz, int(self.Nzn))

    def _detect_sim_name(self):
        """Auto-detect simulation name from h5hut files in directory."""
        for f in os.listdir(self.results_dir):
            if f.endswith('.h5') and 'Fields' in f:
                # Format: SimName-Fields_000000.h5
                return f.split('-Fields_')[0]
        raise FileNotFoundError(
            f"No h5hut Fields files found in {self.results_dir}")

    def _read_settings_h5hut(self):
        """Read simulation settings from h5hut field file."""
        # Try to find settings from the first available field file
        for f in sorted(os.listdir(self.results_dir)):
            if f.endswith('.h5') and 'Fields' in f:
                filepath = os.path.join(self.results_dir, f)
                with h5py.File(filepath, 'r') as fd:
                    # h5hut stores grid info in the file
                    step = list(fd.keys())[0]
                    block = fd[step]['Block']
                    # Get field shape to determine grid size
                    first_field = list(block.keys())[0]
                    shape = fd[step]['Block'][first_field]['0'].shape
                    self.Nxn = shape[0]
                    self.Nyn = shape[1]
                    self.Nzn = shape[2]
                break

        # Read Lx, Ly, Lz from input file if available
        inp_files = [f for f in os.listdir(self.results_dir) if f.endswith('.inp')]
        if inp_files:
            self._read_inp(os.path.join(self.results_dir, inp_files[0]))
        else:
            # Try parent directory
            parent = os.path.dirname(self.results_dir)
            inp_files = [f for f in os.listdir(parent) if f.endswith('.inp')]
            if inp_files:
                self._read_inp(os.path.join(parent, inp_files[0]))
            else:
                print("WARNING: No .inp file found. Using grid size as domain size.")
                self.Lx = float(self.Nxn)
                self.Ly = float(self.Nyn)
                self.Lz = float(self.Nzn)

    def _read_inp(self, filepath):
        """Parse ECsim input file for domain parameters."""
        self.Lx = self.Ly = self.Lz = None
        self.dt = None
        self.ns = None
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or '=' not in line:
                    continue
                key, val = line.split('=', 1)
                key = key.strip()
                val = val.split('#')[0].strip()
                if key == 'Lx':
                    self.Lx = float(val)
                elif key == 'Ly':
                    self.Ly = float(val)
                elif key == 'Lz':
                    self.Lz = float(val)
                elif key == 'dt':
                    self.dt = float(val)
                elif key == 'ns':
                    self.ns = int(val)

    def interpolate_field_at_point(self, field_3d, point):
        """
        Trilinear interpolation of a 3D field at an arbitrary point.

        Parameters
        ----------
        field_3d : ndarray
            3D field array on the simulation grid.
        point : array_like, shape (3,)
            [x, y, z] coordinates.

        Returns
        -------
        value : float
            Interpolated field value.
        """
        # Ensure point is within domain
        x, y, z = point
        x = np.clip(x, self.x_grid[0], self.x_grid[-1])
        y = np.clip(y, self.y_grid[0], self.y_grid[-1])
        z = np.clip(z, self.z_grid[0], self.z_grid[-1])

        interp = RegularGridInterpolator(
            (self.x_grid, self.y_grid, self.z_grid),
            field_3d, method='linear', bounds_error=False,
            fill_value=None
        )
        return float(interp(np.array([[x, y, z]])))

    def interpolate_fields_at_points(self, field_3d, points):
        """
        Interpolate a 3D field at multiple points simultaneously.

        Parameters
        ----------
        field_3d : ndarray
            3D field array.
        points : ndarray, shape (N, 3)
            Array of [x, y, z] positions.

        Returns
        -------
        values : ndarray, shape (N,)
        """
        points = np.array(points)
        points[:, 0] = np.clip(points[:, 0], self.x_grid[0], self.x_grid[-1])
        points[:, 1] = np.clip(points[:, 1], self.y_grid[0], self.y_grid[-1])
        points[:, 2] = np.clip(points[:, 2], self.z_grid[0], self.z_grid[-1])

        interp = RegularGridInterpolator(
            (self.x_grid, self.y_grid, self.z_grid),
            field_3d, method='linear', bounds_error=False,
            fill_value=None
        )
        return interp(points)

    def sample_cycle(self, cycle, sc_positions):
        """
        Sample all field quantities at spacecraft positions for a given cycle.

        Parameters
        ----------
        cycle : int
            Simulation cycle number.
        sc_positions : ndarray, shape (4, 3)
            Positions of 4 spacecraft.

        Returns
        -------
        data : dict
            Dictionary with field values at each spacecraft.
            Keys: 'Ex', 'Ey', 'Ez', 'Bx', 'By', 'Bz', etc.
            Values: ndarray, shape (4,)
        """
        field_names = ['Ex', 'Ey', 'Ez', 'Bxn', 'Byn', 'Bzn']

        if self.file_format == 'h5hut':
            read_names = ['Ex', 'Ey', 'Ez', 'Bx', 'By', 'Bz']
        else:
            read_names = [
                '/fields/Ex/', '/fields/Ey/', '/fields/Ez/',
                '/fields/Bx/', '/fields/By/', '/fields/Bz/'
            ]

        data = {}
        for fname, rname in zip(field_names, read_names):
            field_3d = self.dataset.readField(rname, cycle)
            # readhdf returns transposed data; handle accordingly
            if self.file_format == 'hdf5':
                # DataSet.readField returns data_g.T -> shape is (Nzn, Nyn, Nxn)
                field_3d = field_3d.T  # back to (Nxn, Nyn, Nzn)
            data[fname] = self.interpolate_fields_at_points(field_3d,
                                                            sc_positions)

        # Also try to read moments (density, current) if available
        moment_fields = {}
        if self.file_format == 'h5hut':
            moment_fields = {'rho_0': 'rho_0', 'Jx_0': 'Jx_0',
                             'Jy_0': 'Jy_0', 'Jz_0': 'Jz_0'}
        else:
            moment_fields = {
                'rho_0': '/moments/species_0/rho/',
                'Jx_0': '/moments/species_0/Jx/',
                'Jy_0': '/moments/species_0/Jy/',
                'Jz_0': '/moments/species_0/Jz/',
            }

        for fname, rname in moment_fields.items():
            try:
                field_3d = self.dataset.readField(rname, cycle)
                if self.file_format == 'hdf5':
                    field_3d = field_3d.T
                data[fname] = self.interpolate_fields_at_points(field_3d,
                                                                sc_positions)
            except Exception:
                pass  # Moments may not be available at all cycles

        return data

    def fly_trajectory(self, trajectory, formation, cycle_start, cycle_end,
                       cycle_step=1, fields_output_cycle=1):
        """
        Fly the spacecraft formation along a trajectory, sampling fields
        at each cycle.

        The trajectory is mapped to cycles: point i of the trajectory
        corresponds to cycle_start + i * cycle_step.

        Parameters
        ----------
        trajectory : ndarray, shape (N, 3)
            Center-of-formation positions at each time step.
        formation : SpacecraftFormation
            The spacecraft formation.
        cycle_start : int
            First simulation cycle to read.
        cycle_end : int
            Last simulation cycle.
        cycle_step : int
            Step between cycles (must match FieldOutputCycle from input).
        fields_output_cycle : int
            FieldOutputCycle from the simulation input file.

        Returns
        -------
        results : dict
            'time': array of times,
            'positions': (N_times, 4, 3) array of spacecraft positions,
            'sc1'..'sc4': dicts with time series per spacecraft,
            'curlometer_J': (N_times, 3) current from curlometer,
            'div_B': (N_times,) divergence of B (quality check).
        """
        cycles = np.arange(cycle_start, cycle_end + 1, cycle_step)
        n_steps = min(len(trajectory), len(cycles))
        cycles = cycles[:n_steps]
        trajectory = trajectory[:n_steps]

        print(f"Flying {n_steps} steps from cycle {cycles[0]} to {cycles[-1]}")

        # Initialize storage
        results = {
            'cycles': cycles,
            'time': cycles * (self.dt if self.dt else 1.0),
            'positions': np.zeros((n_steps, 4, 3)),
        }
        for sc in range(4):
            results[f'sc{sc + 1}'] = {}

        all_field_names = None

        for i, cycle in enumerate(cycles):
            if i % 10 == 0:
                print(f"  Processing cycle {cycle} ({i + 1}/{n_steps})...")

            # Get 4 spacecraft positions
            sc_pos = formation.get_positions(trajectory[i])
            results['positions'][i] = sc_pos

            # Sample fields
            data = self.sample_cycle(cycle, sc_pos)

            if all_field_names is None:
                all_field_names = list(data.keys())
                for sc in range(4):
                    for fname in all_field_names:
                        results[f'sc{sc + 1}'][fname] = np.zeros(n_steps)

            for fname in all_field_names:
                for sc in range(4):
                    results[f'sc{sc + 1}'][fname][i] = data[fname][sc]

        # Compute multi-spacecraft products
        results['curlometer_J'] = self._curlometer(results)
        results['div_B'] = self._div_B(results)
        results['field_names'] = all_field_names

        return results

    def _curlometer(self, results):
        """
        Compute current density using the curlometer technique.
        J = (1/mu_0) * curl(B) estimated from the 4-spacecraft tetrahedron.

        Uses the method of Dunlop et al. (1988) / Robert et al. (1998).
        In normalized simulation units, mu_0 = 1.

        Returns
        -------
        J : ndarray, shape (N, 3)
            Current density [Jx, Jy, Jz].
        """
        n_steps = len(results['cycles'])
        J = np.zeros((n_steps, 3))

        for i in range(n_steps):
            pos = results['positions'][i]  # (4, 3)
            B = np.zeros((4, 3))
            for sc in range(4):
                key = f'sc{sc + 1}'
                B[sc, 0] = results[key].get('Bxn', results[key].get('Bx', np.zeros(n_steps)))[i]
                B[sc, 1] = results[key].get('Byn', results[key].get('By', np.zeros(n_steps)))[i]
                B[sc, 2] = results[key].get('Bzn', results[key].get('Bz', np.zeros(n_steps)))[i]

            # Reciprocal vectors method
            # k_alpha = (r_beta x r_gamma) / (r_alpha . (r_beta x r_gamma))
            # where r_alpha = pos[alpha] - pos[0] (relative to SC1)
            r = pos[1:] - pos[0]  # (3, 3) relative positions

            vol = np.dot(r[0], np.cross(r[1], r[2]))
            if abs(vol) < 1e-20:
                continue

            # Reciprocal vectors for vertices 1, 2, 3
            k = np.zeros((3, 3))
            k[0] = np.cross(r[1], r[2]) / vol
            k[1] = np.cross(r[2], r[0]) / vol
            k[2] = np.cross(r[0], r[1]) / vol

            # curl B = sum_{alpha=1}^{3} k_alpha x (B_alpha - B_0)
            dB = B[1:] - B[0]  # (3, 3)
            for alpha in range(3):
                J[i] += np.cross(k[alpha], dB[alpha])

        return J

    def _div_B(self, results):
        """
        Compute div(B) from the tetrahedron as a quality check.
        Should be ~0 if the interpolation and data are good.

        Returns
        -------
        div_B : ndarray, shape (N,)
        """
        n_steps = len(results['cycles'])
        div_B = np.zeros(n_steps)

        for i in range(n_steps):
            pos = results['positions'][i]
            B = np.zeros((4, 3))
            for sc in range(4):
                key = f'sc{sc + 1}'
                B[sc, 0] = results[key].get('Bxn', results[key].get('Bx', np.zeros(n_steps)))[i]
                B[sc, 1] = results[key].get('Byn', results[key].get('By', np.zeros(n_steps)))[i]
                B[sc, 2] = results[key].get('Bzn', results[key].get('Bz', np.zeros(n_steps)))[i]

            r = pos[1:] - pos[0]
            vol = np.dot(r[0], np.cross(r[1], r[2]))
            if abs(vol) < 1e-20:
                continue

            k = np.zeros((3, 3))
            k[0] = np.cross(r[1], r[2]) / vol
            k[1] = np.cross(r[2], r[0]) / vol
            k[2] = np.cross(r[0], r[1]) / vol

            dB = B[1:] - B[0]
            for alpha in range(3):
                div_B[i] += np.dot(k[alpha], dB[alpha])

        return div_B


def plot_results(results, output_dir='.', prefix='synthetic_mms'):
    """
    Generate publication-quality plots of synthetic spacecraft data.

    Produces:
      1. Multi-panel time series (like MMS quicklook plots)
      2. Curlometer current vs simulation current
      3. B-field components across current sheet
      4. Spacecraft trajectory overview
    """
    time = results['time']
    cycles = results['cycles']

    # ===== Plot 1: MMS-style multi-panel time series =====
    fig = plt.figure(figsize=(12, 16))
    gs = GridSpec(6, 1, hspace=0.3)

    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']  # MMS1-4 colors
    sc_labels = ['MMS1', 'MMS2', 'MMS3', 'MMS4']

    # Panel 1: Bx (reconnecting component)
    ax1 = fig.add_subplot(gs[0])
    bx_key = 'Bxn' if 'Bxn' in results['sc1'] else 'Bx'
    for sc in range(4):
        ax1.plot(time, results[f'sc{sc + 1}'][bx_key],
                 color=colors[sc], label=sc_labels[sc], linewidth=0.8)
    ax1.set_ylabel(r'$B_x$')
    ax1.legend(loc='upper right', ncol=4, fontsize=8)
    ax1.set_title('Synthetic MMS Observations')

    # Panel 2: By (guide field / Hall)
    ax2 = fig.add_subplot(gs[1], sharex=ax1)
    by_key = 'Byn' if 'Byn' in results['sc1'] else 'By'
    for sc in range(4):
        ax2.plot(time, results[f'sc{sc + 1}'][by_key],
                 color=colors[sc], linewidth=0.8)
    ax2.set_ylabel(r'$B_y$')

    # Panel 3: Bz
    ax3 = fig.add_subplot(gs[2], sharex=ax1)
    bz_key = 'Bzn' if 'Bzn' in results['sc1'] else 'Bz'
    for sc in range(4):
        ax3.plot(time, results[f'sc{sc + 1}'][bz_key],
                 color=colors[sc], linewidth=0.8)
    ax3.set_ylabel(r'$B_z$')

    # Panel 4: |B|
    ax4 = fig.add_subplot(gs[3], sharex=ax1)
    for sc in range(4):
        Bmag = np.sqrt(
            results[f'sc{sc + 1}'][bx_key]**2 +
            results[f'sc{sc + 1}'][by_key]**2 +
            results[f'sc{sc + 1}'][bz_key]**2
        )
        ax4.plot(time, Bmag, color=colors[sc], linewidth=0.8)
    ax4.set_ylabel(r'$|B|$')

    # Panel 5: Curlometer J
    ax5 = fig.add_subplot(gs[4], sharex=ax1)
    J = results['curlometer_J']
    ax5.plot(time, J[:, 0], 'r-', label=r'$J_x$', linewidth=0.8)
    ax5.plot(time, J[:, 1], 'g-', label=r'$J_y$', linewidth=0.8)
    ax5.plot(time, J[:, 2], 'b-', label=r'$J_z$', linewidth=0.8)
    ax5.set_ylabel(r'$J$ (curlometer)')
    ax5.legend(loc='upper right', ncol=3, fontsize=8)

    # Panel 6: div(B) quality check
    ax6 = fig.add_subplot(gs[5], sharex=ax1)
    ax6.plot(time, results['div_B'], 'k-', linewidth=0.8)
    ax6.set_ylabel(r'$\nabla \cdot B$')
    ax6.set_xlabel('Time (simulation units)')

    plt.savefig(os.path.join(output_dir, f'{prefix}_timeseries.png'),
                dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved: {prefix}_timeseries.png")

    # ===== Plot 2: Spacecraft trajectory overview =====
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    pos = results['positions']  # (N, 4, 3)
    for sc in range(4):
        axes[0].plot(pos[:, sc, 0], pos[:, sc, 1],
                     color=colors[sc], label=sc_labels[sc], linewidth=1)
        axes[0].plot(pos[0, sc, 0], pos[0, sc, 1], 'o',
                     color=colors[sc], markersize=8)
    axes[0].set_xlabel('x')
    axes[0].set_ylabel('y')
    axes[0].set_title('Spacecraft Trajectories (x-y)')
    axes[0].legend()
    axes[0].set_aspect('equal')

    # Formation quality over time
    formation = SpacecraftFormation()
    Q = np.array([formation.get_quality(pos[i]) for i in range(len(pos))])
    axes[1].plot(time, Q, 'k-')
    axes[1].set_xlabel('Time')
    axes[1].set_ylabel('Tetrahedron Quality $Q_T$')
    axes[1].set_title('Formation Quality')
    axes[1].set_ylim([0, 1.1])

    plt.savefig(os.path.join(output_dir, f'{prefix}_trajectory.png'),
                dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved: {prefix}_trajectory.png")


def save_results(results, output_dir='.', prefix='synthetic_mms'):
    """
    Save results in ASCII format (one file per spacecraft, like MMS CDF).
    """
    for sc in range(4):
        fname = os.path.join(output_dir, f'{prefix}_sc{sc + 1}.dat')
        key = f'sc{sc + 1}'
        fields = results['field_names']

        with open(fname, 'w') as f:
            # Header
            f.write(f"# Synthetic MMS{sc + 1} data from ECsim simulation\n")
            f.write(f"# Columns: cycle time x y z ")
            f.write(" ".join(fields))
            f.write(" Jx_curl Jy_curl Jz_curl\n")
            f.write("#" + "-" * 78 + "\n")

            for i in range(len(results['cycles'])):
                line = f"{results['cycles'][i]:8d} "
                line += f"{results['time'][i]:12.5e} "
                line += f"{results['positions'][i, sc, 0]:12.5e} "
                line += f"{results['positions'][i, sc, 1]:12.5e} "
                line += f"{results['positions'][i, sc, 2]:12.5e} "
                for fname_field in fields:
                    line += f"{results[key][fname_field][i]:13.6e} "
                line += f"{results['curlometer_J'][i, 0]:13.6e} "
                line += f"{results['curlometer_J'][i, 1]:13.6e} "
                line += f"{results['curlometer_J'][i, 2]:13.6e}"
                f.write(line + "\n")

        print(f"Saved: {fname}")


# ============================================================
# Command-line interface
# ============================================================
def main():
    parser = argparse.ArgumentParser(
        description='Synthetic MMS spacecraft through ECsim simulations')
    parser.add_argument('--results', required=True,
                        help='Path to simulation results directory')
    parser.add_argument('--format', default='h5hut',
                        choices=['h5hut', 'hdf5'],
                        help='Output file format')
    parser.add_argument('--sim-name', default=None,
                        help='Simulation name (for h5hut format)')
    parser.add_argument('--trajectory', default='crossing',
                        choices=['crossing', 'sweep', 'orbit', 'custom'],
                        help='Trajectory type')
    parser.add_argument('--separation', type=float, default=0.5,
                        help='Inter-spacecraft separation (d_i)')
    parser.add_argument('--cycle-start', type=int, default=0,
                        help='First cycle')
    parser.add_argument('--cycle-end', type=int, default=10000,
                        help='Last cycle')
    parser.add_argument('--cycle-step', type=int, default=1000,
                        help='Cycle step (match FieldOutputCycle)')
    parser.add_argument('--y-cs', type=float, default=None,
                        help='Y-position of current sheet (default: Ly/4)')
    parser.add_argument('--output-dir', default='.',
                        help='Output directory for results')
    parser.add_argument('--prefix', default='synthetic_mms',
                        help='Output file prefix')

    args = parser.parse_args()

    # Initialize
    print("Initializing synthetic spacecraft...")
    synth = SyntheticSpacecraft(args.results, args.format, args.sim_name)
    formation = SpacecraftFormation(separation=args.separation)
    traj_gen = TrajectoryGenerator(synth.Lx, synth.Ly, synth.Lz)

    # Current sheet position (Double Harris: sheets at Ly/4 and 3Ly/4)
    y_cs = args.y_cs if args.y_cs else synth.Ly / 4.0

    # Generate trajectory
    n_cycles = (args.cycle_end - args.cycle_start) // args.cycle_step + 1
    if args.trajectory == 'crossing':
        print(f"Generating current sheet crossing at y={y_cs:.1f}")
        trajectory = traj_gen.current_sheet_crossing(y_cs, n_points=n_cycles)
    elif args.trajectory == 'sweep':
        trajectory = traj_gen.dawn_dusk_sweep(y_cs, n_points=n_cycles)
    elif args.trajectory == 'orbit':
        center = [synth.Lx / 2, y_cs, synth.Lz / 2]
        trajectory = traj_gen.orbit(center, radius=3.0, n_points=n_cycles)
    else:
        raise ValueError("Custom trajectories must be defined in script")

    print(f"Formation: tetrahedron, separation = {args.separation} d_i")
    print(f"Quality factor: {formation.get_quality():.3f}")

    # Fly the trajectory
    results = synth.fly_trajectory(
        trajectory, formation,
        args.cycle_start, args.cycle_end, args.cycle_step
    )

    # Save and plot
    os.makedirs(args.output_dir, exist_ok=True)
    save_results(results, args.output_dir, args.prefix)
    plot_results(results, args.output_dir, args.prefix)

    print("\nDone! Results ready for MMS comparison.")


if __name__ == '__main__':
    main()
