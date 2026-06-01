"""
Phase Transition Comparison: Vicsek Model vs. Ising Model
==========================================================
Reproduces key figures from Vicsek et al. (1995) and compares the
order-disorder phase transition with the classical Ising model.

Vicsek model: noise η drives transition (order parameter = avg velocity)
Ising model:  temperature T drives transition (order parameter = magnetization)

Author: Tianmeng Zhang
"""

import numpy as np
import matplotlib.pyplot as plt


# ── Vicsek Model ──────────────────────────────────────────────────────────────

def vicsek_model(N, L, eta, num_steps, v0=0.03, r=1.0):
    """
    Simulate the Vicsek flocking model and return the final order parameter.

    Parameters
    ----------
    N         : number of particles
    L         : domain size (L x L with periodic BC)
    eta       : noise amplitude in [0, 2π·eta]
    num_steps : number of time steps
    v0        : particle speed
    r         : interaction radius

    Returns
    -------
    avg_velocity : scalar order parameter φ ∈ [0, 1]
                  1 = perfect alignment, 0 = complete disorder
    """
    positions = np.random.rand(N, 2) * L
    angles = np.random.rand(N) * 2 * np.pi

    def distance(p1, p2):
        return np.sqrt((p1[0] - p2[0])**2 + (p1[1] - p2[1])**2)

    def update_velocities(positions, angles, eta):
        new_angles = np.zeros_like(angles)
        for i in range(N):
            neighbors = [j for j in range(N)
                         if i != j and distance(positions[i], positions[j]) < r]
            if neighbors:
                sin_sum = np.sum(np.sin(angles[neighbors]))
                cos_sum = np.sum(np.cos(angles[neighbors]))
                new_angles[i] = np.arctan2(sin_sum, cos_sum) + eta * (np.random.rand() - 0.5)
            else:
                new_angles[i] = angles[i] + eta * (np.random.rand() - 0.5)
        return new_angles

    for _ in range(num_steps):
        angles = update_velocities(positions, angles, eta)
        positions[:, 0] += v0 * np.cos(angles)
        positions[:, 1] += v0 * np.sin(angles)
        positions = np.mod(positions, L)

    return np.sqrt(np.mean(np.cos(angles))**2 + np.mean(np.sin(angles))**2)


def scan_vicsek_vs_noise(N=100, L=10.0, num_steps=2000,
                          eta_min=0.0, eta_max=5.0, n_points=20):
    """Sweep noise η and record order parameter φ. Reproduces Vicsek Fig 2(a)."""
    eta_values = np.linspace(eta_min, eta_max, n_points)
    avg_velocities = [vicsek_model(N, L, eta, num_steps) for eta in eta_values]
    return eta_values, avg_velocities


def scan_vicsek_vs_density(eta=2.0, L=10.0, num_steps=2000,
                            N_values=None):
    """Sweep particle density and record order parameter. Reproduces Vicsek Fig 2(b)."""
    if N_values is None:
        N_values = [40, 100, 400, 1000, 4000, 10000]
    densities = [N / L**2 for N in N_values]
    avg_velocities = [vicsek_model(N, L, eta, num_steps) for N in N_values]
    return densities, avg_velocities


# ── Ising Model ───────────────────────────────────────────────────────────────

def ising_model(L, T, num_steps):
    """
    Simulate the 2D Ising model with Metropolis algorithm.

    Parameters
    ----------
    L         : lattice size (L x L)
    T         : temperature
    num_steps : number of Monte Carlo sweeps

    Returns
    -------
    magnetization : |<M>| / N², order parameter ∈ [0, 1]
    """
    spins = np.random.choice([-1, 1], size=(L, L))

    for _ in range(num_steps):
        for _ in range(L * L):
            i, j = np.random.randint(0, L, size=2)
            # Energy change for flipping spin (i,j)
            delta_E = 2 * spins[i, j] * (
                spins[(i + 1) % L, j] + spins[(i - 1) % L, j] +
                spins[i, (j + 1) % L] + spins[i, (j - 1) % L]
            )
            if delta_E < 0 or np.random.rand() < np.exp(-delta_E / T):
                spins[i, j] = -spins[i, j]

    return np.abs(np.sum(spins)) / (L * L)


def scan_ising_vs_temperature(L=20, num_steps=1000,
                               T_min=1.0, T_max=4.0, n_points=20):
    """Sweep temperature T and record magnetization."""
    T_values = np.linspace(T_min, T_max, n_points)
    magnetizations = [ising_model(L, T, num_steps) for T in T_values]
    return T_values, magnetizations


# ── Plotting ──────────────────────────────────────────────────────────────────

def plot_phase_transition_comparison(save_path="results/phase_transition_comparison.png"):
    """
    Reproduce the Vicsek vs Ising phase transition comparison figure.
    Shows the analogy between noise-driven (Vicsek) and
    temperature-driven (Ising) order-disorder transitions.
    """
    import os
    os.makedirs(os.path.dirname(save_path), exist_ok=True)

    print("Running Vicsek model sweep...")
    eta_values, avg_velocities = scan_vicsek_vs_noise()

    print("Running Ising model sweep...")
    T_values, magnetizations = scan_ising_vs_temperature()

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    axes[0].plot(eta_values, avg_velocities, marker='o', linestyle='-', color='b')
    axes[0].set_xlabel('Noise level (η)')
    axes[0].set_ylabel('Average Velocity (φ)')
    axes[0].set_title('Vicsek Model: Order Parameter vs. Noise')
    axes[0].grid(True)

    axes[1].plot(T_values, magnetizations, marker='o', linestyle='-', color='r')
    axes[1].set_xlabel('Temperature (T)')
    axes[1].set_ylabel('Magnetization')
    axes[1].set_title('Ising Model: Magnetization vs. Temperature')
    axes[1].grid(True)

    plt.suptitle('Phase Transition Analogy: Vicsek (noise-driven) vs. Ising (thermal)',
                 fontsize=13)
    plt.tight_layout()
    plt.savefig(save_path, dpi=300)
    plt.show()
    print(f"Saved to {save_path}")


def plot_vicsek_fig2(save_path="results/vicsek_fig2.png"):
    """Reproduce both panels of Figure 2 from Vicsek et al. (1995)."""
    import os
    os.makedirs(os.path.dirname(save_path), exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Panel (a): order parameter vs noise for different N
    print("Scanning Fig 2(a): φ vs η for different N...")
    N_list = [100, 400, 1000, 2000, 10000]
    for N in N_list:
        eta_vals, phi_vals = scan_vicsek_vs_noise(N=N)
        axes[0].plot(eta_vals, phi_vals, marker='o', label=f'N={N}')
    axes[0].set_xlabel('Noise level (η)')
    axes[0].set_ylabel('Order parameter (φ)')
    axes[0].set_title('Fig 2(a): φ vs η (fixed density ρ=8.0)')
    axes[0].legend()
    axes[0].grid(True)

    # Panel (b): order parameter vs density, fixed eta
    print("Scanning Fig 2(b): φ vs density...")
    densities, avg_vels = scan_vicsek_vs_density()
    axes[1].plot(densities, avg_vels, marker='o', linestyle='--', color='g')
    axes[1].set_xlabel('Density (ρ = N/L²)')
    axes[1].set_ylabel('Average Velocity (φ)')
    axes[1].set_title('Fig 2(b): φ vs ρ (η=2.0)')
    axes[1].grid(True)

    plt.tight_layout()
    plt.savefig(save_path, dpi=300)
    plt.show()
    print(f"Saved to {save_path}")


# ── Entry point ───────────────────────────────────────────────────────────────
if __name__ == "__main__":
    plot_phase_transition_comparison()
    plot_vicsek_fig2()
