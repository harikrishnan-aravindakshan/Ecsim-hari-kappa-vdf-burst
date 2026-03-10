import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import matplotlib.animation as animation
from scipy.interpolate import interp1d
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib import cm

# Try importing ipywidgets for interactivity (works in Jupyter)
try:
    from ipywidgets import interact, FloatSlider
    interactive_available = True
except ImportError:
    interactive_available = False

def draw_earth_sun_diagram(R0_mp=5.0, alpha=0.58, p_bs=14.0, flow_speed=1.0):
    """
    Draw an Earth–Sun magnetosphere diagram with the following features:
      • Dayside magnetopause using a simplified Shue et al. model:
            r(θ) = R0_mp * [2/(1+cosθ)]^alpha
        (θ is taken from 0 to ~0.98π to avoid divergence on the nightside.)
      • A smooth tail is appended using an elliptical arc.
      • Bow shock modeled as a polar parabola:
            r_bs(θ) = p_bs/(1+cosθ)
        for θ in [–π/2, π/2] (drawn and then mirrored).
      • Solar–wind flow is shown via a continuous streamplot.
      • Several dipole magnetic field lines (r = L * sin²θ) are plotted.
      • Regions are filled with semi-transparent colors.
      • A scale bar and annotated labels provide physical context.
    
    The inputs are:
      R0_mp      : subsolar magnetopause distance (diagram units)
      alpha      : exponent defining the magnetopause shape
      p_bs       : parameter for bow shock; subsolar shock distance is approximately p_bs/2
      flow_speed : magnitude of the solar-wind flow
    """
    fig, ax = plt.subplots(figsize=(12, 8), facecolor='white')
    
    # ----- Earth -----
    re = 0.5  # Earth's radius (in diagram units)
    earth = Circle((0, 0), re, color="royalblue", zorder=10, label="Earth")
    ax.add_patch(earth)
    
    # ----- Dayside Magnetopause (Simplified Shue model) -----
    # We avoid the divergence on the nightside by limiting theta.
    theta_mp = np.linspace(0, 2* np.pi, 300)
    r_mp = R0_mp * (2 / (1 + np.cos(theta_mp)))**alpha
    # Convert to Cartesian (flip x-axis so the Sun is to the left)
    x_mp = -r_mp * np.cos(theta_mp)
    y_mp = r_mp * np.sin(theta_mp)
    
    # ----- Append the Tail -----
    # Use the last point of the dayside curve (nearly at θ = 0.98π) as pivot.
    y_end = y_mp[-1]
    x_tail_endpoint = 8   # arbitrarily chosen for a pleasing tail length
    t_tail = np.linspace(0, np.pi/2, 50)
    tail_x = x_tail_endpoint * np.sin(t_tail)
    tail_y = y_end * np.cos(t_tail)
    # Upper half of the full magnetopause boundary:
    x_mp_full_upper = np.concatenate([x_mp, tail_x])
    y_mp_full_upper = np.concatenate([y_mp, tail_y])
    # Mirror the upper half to get the complete closed boundary.
    x_mp_full = np.concatenate([x_mp_full_upper, x_mp_full_upper[::-1]])
    y_mp_full = np.concatenate([y_mp_full_upper, -y_mp_full_upper[::-1]])
    
    ax.plot(x_mp_full, y_mp_full, 'g-', linewidth=2, label="Magnetopause")
    
    # ----- Bow Shock (Polar Parabola) -----
    # Use the dayside: θ from –π/2 to π/2.
    theta_bs = np.linspace(-np.pi, np.pi, 150)
    r_bs = p_bs / (1 + np.cos(theta_bs))
    x_bs = -r_bs * np.cos(theta_bs)
    y_bs = r_bs * np.sin(theta_bs)
    # Mirror for a full shape.
    x_bs_full = np.concatenate([x_bs, x_bs[::-1]])
    y_bs_full = np.concatenate([y_bs, -y_bs[::-1]])
    
    ax.plot(x_bs_full, y_bs_full, 'r-', linewidth=2.5, label="Bow Shock")
    

    
    # ----- Solar-Wind Flow (Streamplot) -----
    X, Y = np.meshgrid(np.linspace(-18, -6.5, 40), np.linspace(-10, 10, 40))
    U = np.ones_like(X) * flow_speed  # uniform leftward flow
    V = np.zeros_like(Y)
    ax.streamplot(X, Y, U, V, color='blue', density=0.5, linewidth=1, arrowsize=1.5)
    
    # ----- Dipole Magnetic Field Lines -----
    # A simple dipole field line in spherical coordinates: r = L * sin²(θ).
    # Plot several L-shells (in Earth radii).
    for L in [1.5, 2.5]:
        theta_line = np.linspace(-np.pi, np.pi - 0.01, 200)
        r_line = -L * (np.sin(theta_line))**2
        x_line = r_line * np.sin(theta_line)
        y_line = r_line * np.cos(theta_line)
        ax.plot(x_line, y_line, color='magenta', linestyle='--', linewidth=1)
    
    # ----- Labels -----
    ax.text(-17, 0, "SOLAR WIND", fontsize=14, ha='center', va='center',
            rotation=90, fontweight='bold')
    ax.text(-12, 3.5, "UPSTREAM\n(Pristine Solar Wind)", fontsize=12, ha='center', va='center',
            fontweight='bold', bbox=dict(facecolor='lightyellow', alpha=0.7, boxstyle='round,pad=0.5'))
    ax.text(-4, -1, "DOWNSTREAM\n(Magnetosheath)\n(Processed Plasma)", fontsize=12, ha='center', va='center',
            fontweight='bold', bbox=dict(facecolor='mistyrose', alpha=0.7, boxstyle='round,pad=0.5'))
    ax.text(1, 1.1, "MAGNETOSPHERE", fontsize=10, ha='center', va='center',
            color='navy', bbox=dict(facecolor='lightcyan', alpha=0.7, boxstyle='round,pad=0.3'))
    ax.text(0, 0, "E", color='white', ha='center', va='center', fontweight='bold')
    ax.text(0, -0.8, "Earth", ha='center', va='center', fontweight='bold')
    ax.text(-18, -4, "← TO SUN", fontsize=12, ha='left', va='center', fontweight='bold')
    
    # ----- Scale Bar -----
    scalex, scaley = 1, 0
    ax.plot([10, 10+scalex], [-9, -9+scaley], 'k-', lw=3)
    ax.text(10+scalex/2, -9.5, "1 Re", ha='center', va='top', fontsize=10)
    
    # ----- Aesthetics -----
    ax.set_xlim(-18, 16)
    ax.set_ylim(-10, 10)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title("Earth-Sun System with Bow Shock & Magnetosphere\n(Interactive Scientific Model)", 
                 fontsize=16, fontweight='bold', pad=20)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=3)
    plt.tight_layout()
    plt.show()
    return fig

def animate_earth_sun_diagram():
    """
    Create an animation showing how the magnetosphere and bow shock boundaries
    respond to time‐varying solar–wind conditions. In this example the parameters
    R0_mp and p_bs oscillate with time (simulating solar–wind dynamic pressure variations).
    """
    fig, ax = plt.subplots(figsize=(12, 8), facecolor='white')
    
    re = 0.5
    # Fix Earth (static)
    earth = Circle((0, 0), re, color="royalblue", zorder=10)
    ax.add_patch(earth)
    
    # Pre-create line objects for magnetopause and bow shock.
    mp_line, = ax.plot([], [], 'g-', linewidth=2, label="Magnetopause")
    bs_line, = ax.plot([], [], 'r-', linewidth=2.5, label="Bow Shock")
    
    # Plot static dipole field lines.
    for L in [1.5, 2.5, 3.5, 4.5]:
        theta_line = np.linspace(0.01, np.pi - 0.01, 200)
        r_line = L * (np.cos(theta_line))**2
        x_line = r_line * np.cos(theta_line)
        y_line = r_line * np.sin(theta_line)
        ax.plot(x_line, y_line, color='magenta', linestyle='--', linewidth=1)
    
    # Add static solar-wind streamlines.
    X, Y = np.meshgrid(np.linspace(-18, 16, 40), np.linspace(-10, 10, 40))
    U = np.ones_like(X)
    V = np.zeros_like(Y)
    ax.streamplot(X, Y, U, V, color='blue', density=0.5, linewidth=1, arrowsize=1.5)
    
    # Static labels and scale bar.
    ax.text(-17, 0, "SOLAR WIND", fontsize=14, ha='center', va='center',
            rotation=90, fontweight='bold')
    ax.text(-12, 3.5, "UPSTREAM\n(Pristine Solar Wind)", fontsize=12, ha='center', va='center',
            fontweight='bold', bbox=dict(facecolor='lightyellow', alpha=0.7, boxstyle='round,pad=0.5'))
    ax.text(-4, -1, "DOWNSTREAM\n(Magnetosheath)\n(Processed Plasma)", fontsize=12, ha='center', va='center',
            fontweight='bold', bbox=dict(facecolor='mistyrose', alpha=0.7, boxstyle='round,pad=0.5'))
    ax.text(1, 1.1, "MAGNETOSPHERE", fontsize=10, ha='center', va='center',
            color='navy', bbox=dict(facecolor='lightcyan', alpha=0.7, boxstyle='round,pad=0.3'))
    ax.text(0, 0, "E", color='white', ha='center', va='center', fontweight='bold')
    ax.text(0, -0.8, "Earth", ha='center', va='center', fontweight='bold')
    ax.text(-18, -4, "← TO SUN", fontsize=12, ha='left', va='center', fontweight='bold')
    ax.plot([10, 11], [-9, -9], 'k-', lw=3)
    ax.text(10.5, -9.5, "1 Re", ha='center', va='top', fontsize=10)
    
    ax.set_xlim(-18, 16)
    ax.set_ylim(-10, 10)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title("Animated Earth-Sun Magnetosphere Response", 
                 fontsize=16, fontweight='bold', pad=20)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=3)
    
    def init():
        mp_line.set_data([], [])
        bs_line.set_data([], [])
        return mp_line, bs_line
    
    def animate(frame):
        # Modulate R0_mp and p_bs with a sine function (simulate solar-wind variations)
        t = frame / 20.0
        R0_mp_mod = 5.0 + 0.5 * np.sin(t)
        p_bs_mod = 14.0 + 1.0 * np.sin(t + 0.5)
        
        # Recompute magnetopause.
        theta_mp = np.linspace(0, 0.98 * np.pi, 300)
        r_mp = R0_mp_mod * (2 / (1 + np.cos(theta_mp)))**0.58
        x_mp = -r_mp * np.cos(theta_mp)
        y_mp = r_mp * np.sin(theta_mp)
        y_end = y_mp[-1]
        x_tail_endpoint = 8
        t_tail = np.linspace(0, np.pi/2, 50)
        tail_x = x_tail_endpoint * np.sin(t_tail)
        tail_y = y_end * np.cos(t_tail)
        x_mp_full_upper = np.concatenate([x_mp, tail_x])
        y_mp_full_upper = np.concatenate([y_mp, tail_y])
        x_mp_full = np.concatenate([x_mp_full_upper, x_mp_full_upper[::-1]])
        y_mp_full = np.concatenate([y_mp_full_upper, -y_mp_full_upper[::-1]])
        mp_line.set_data(x_mp_full, y_mp_full)
        
        # Recompute bow shock.
        theta_bs = np.linspace(-np.pi/2, np.pi/2, 150)
        r_bs = p_bs_mod / (1 + np.cos(theta_bs))
        x_bs = -r_bs * np.cos(theta_bs)
        y_bs = r_bs * np.sin(theta_bs)
        x_bs_full = np.concatenate([x_bs, x_bs[::-1]])
        y_bs_full = np.concatenate([y_bs, -y_bs[::-1]])
        bs_line.set_data(x_bs_full, y_bs_full)
        
        return mp_line, bs_line
    
    ani = animation.FuncAnimation(fig, animate, frames=200, init_func=init,
                                  interval=50, blit=True)
    plt.show()
    return ani

# ----- Main Execution -----
if __name__ == "__main__":
    # If running in a Jupyter Notebook with ipywidgets available, display interactive sliders.
    if interactive_available:
        interact(draw_earth_sun_diagram,
                 R0_mp=FloatSlider(value=5.0, min=3.0, max=7.0, step=0.1, description="R0_mp"),
                 alpha=FloatSlider(value=0.58, min=0.4, max=0.8, step=0.01, description="alpha"),
                 p_bs=FloatSlider(value=14.0, min=10.0, max=20.0, step=0.5, description="p_bs"),
                 flow_speed=FloatSlider(value=1.0, min=0.5, max=2.0, step=0.1, description="Flow Speed"))
    else:
        # Otherwise, render a static diagram with default parameters.
        draw_earth_sun_diagram()
    
    # Uncomment the next line to run the animation (in a suitable interactive environment):
    #ani = animate_earth_sun_diagram()
