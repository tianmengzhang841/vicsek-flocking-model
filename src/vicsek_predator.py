"""
Vicsek Model with Predator-Prey Dynamics
=========================================
Simulates collective flocking behavior (Vicsek et al., 1995) extended
with predator-prey interaction using an exponential force decay model.

Author: Tianmeng Zhang
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import os
import re

# ── Parameters ────────────────────────────────────────────────────────────────
N = 100                          # Number of prey agents
L = 10.0                         # Domain size
eta = 0.5                        # Noise level
v0 = 0.03                        # Base speed of agents
r = 1.0                          # Interaction radius
num_steps = 500                  # Simulation steps
predator_speed = 0.02            # Predator speed
predator_influence_distance = 2.0  # Predator effective radius
F_0 = 0.02                       # Maximum predator force
lambda_decay = 0.1               # Force decay constant


# ── Helper functions ──────────────────────────────────────────────────────────

def distance(p1, p2):
    """Euclidean distance between two points."""
    return np.sqrt((p1[0] - p2[0])**2 + (p1[1] - p2[1])**2)


def compute_force(distance_to_predator):
    """
    Exponential decay force from predator to prey.
    F(d) = F0 * exp(-lambda * d)
    Large when close, decays quickly with distance.
    """
    return F_0 * np.exp(-lambda_decay * distance_to_predator)


def adjust_direction(theta_i, theta_p, distance_to_predator):
    """
    Adjust prey direction away from predator.
    Influence is proportional to force (stronger when closer).
    """
    theta_i = np.mod(theta_i, 2 * np.pi)
    theta_p = np.mod(theta_p, 2 * np.pi)
    diff = np.angle(np.exp(1j * (theta_p - theta_i)))

    if 0 < diff < np.pi or -np.pi < diff < 0:
        influence_factor = np.exp(-0.1 * distance_to_predator)
        theta_new = theta_i + influence_factor * (theta_p - theta_i)
    else:
        theta_new = theta_i

    return np.mod(theta_new, 2 * np.pi)


def average_direction_within_radius(positions, angles, predator_position, radius=None):
    """
    Compute average direction of all birds within a given radius of the predator.
    Used to update predator's chase direction.
    """
    if radius is None:
        radius = L
    directions_x, directions_y = [], []
    for i, pos in enumerate(positions):
        if np.linalg.norm(pos - predator_position) <= radius:
            directions_x.append(np.cos(angles[i]))
            directions_y.append(np.sin(angles[i]))
    if directions_x:
        return np.arctan2(np.mean(directions_y), np.mean(directions_x))
    return None


def update_velocities(positions, angles, predator_position, predator_active):
    """
    Update prey directions based on:
      1. Local alignment with neighbors (Vicsek rule)
      2. Repulsion from predator (if active and within influence range)
    """
    new_angles = np.zeros_like(angles)
    for i in range(N):
        neighbors = [j for j in range(N)
                     if i != j and distance(positions[i], positions[j]) < r]

        # Vicsek alignment
        if neighbors:
            sin_sum = np.sum(np.sin(angles[neighbors]))
            cos_sum = np.sum(np.cos(angles[neighbors]))
            new_angle = np.arctan2(sin_sum, cos_sum) + eta * (np.random.rand() - 0.5)
        else:
            new_angle = angles[i] + eta * (np.random.rand() - 0.5)

        # Predator repulsion
        if predator_position is not None and predator_active:
            d = distance(positions[i], predator_position)
            if d < predator_influence_distance:
                # Direction directly away from predator
                away_angle = np.arctan2(
                    positions[i][1] - predator_position[1],
                    positions[i][0] - predator_position[0]
                )
                new_angle = adjust_direction(new_angle, np.mod(away_angle, 2 * np.pi), d)

        new_angles[i] = new_angle
    return new_angles


def update_predator_position(predator_position, predator_direction):
    """Move predator and apply periodic boundary conditions."""
    predator_position[0] += predator_speed * np.cos(predator_direction)
    predator_position[1] += predator_speed * np.sin(predator_direction)
    return np.mod(predator_position, L)


# ── Simulation ────────────────────────────────────────────────────────────────

def run_simulation(save_frames=False, output_folder="frames"):
    positions = np.random.rand(N, 2) * L
    angles = np.random.rand(N) * 2 * np.pi
    predator_position = np.array([L / 2, L / 2])
    predator_direction = np.random.rand() * 2 * np.pi
    predator_active = False
    average_velocities = []

    if save_frames:
        os.makedirs(output_folder, exist_ok=True)

    for step in range(num_steps):
        avg_vel = np.linalg.norm(
            np.mean(np.array([np.cos(angles), np.sin(angles)]), axis=1)
        )
        average_velocities.append(avg_vel)

        # Activate predator once flock is fully ordered
        if avg_vel > 0.99 and not predator_active:
            predator_active = True
            predator_direction = np.mean(angles)
            print(f"Predator activated at step {step}")

        angles = update_velocities(positions, angles, predator_position, predator_active)

        # Update predator direction toward flock
        if predator_active:
            avg_dir = average_direction_within_radius(positions, angles, predator_position)
            if avg_dir is not None:
                predator_direction = avg_dir
            predator_position = update_predator_position(predator_position, predator_direction)

        # Update prey positions (speed boosted near predator)
        for i in range(N):
            d = distance(positions[i], predator_position)
            speed = v0 + (compute_force(d) if predator_active and d < predator_influence_distance else 0)
            positions[i, 0] += speed * np.cos(angles[i])
            positions[i, 1] += speed * np.sin(angles[i])
        positions = np.mod(positions, L)

        # Save frame
        if save_frames:
            fig, ax = plt.subplots(figsize=(6, 6))
            ax.quiver(positions[:, 0], positions[:, 1],
                      np.cos(angles), np.sin(angles),
                      angles, cmap='hsv')
            ax.quiver(predator_position[0], predator_position[1],
                      0.5 * np.cos(predator_direction),
                      0.5 * np.sin(predator_direction),
                      color='red', scale=5, width=0.005, label='Predator')
            ax.set_xlim(0, L); ax.set_ylim(0, L)
            ax.set_title(f'Step {step}')
            ax.legend()
            fig.savefig(os.path.join(output_folder, f'step_{step:04d}.png'), dpi=150)
            plt.close(fig)

    return average_velocities


def plot_average_velocity(average_velocities, save_path="results/avg_velocity.png"):
    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plt.figure(figsize=(10, 5))
    plt.plot(average_velocities, label='Average Velocity')
    plt.xlabel('Timestep')
    plt.ylabel('Average Velocity')
    plt.title('Average Velocity vs. Timestep (with Predator)')
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(save_path, dpi=300)
    plt.show()
    print(f"Saved to {save_path}")


# ── Entry point ───────────────────────────────────────────────────────────────
if __name__ == "__main__":
    avg_velocities = run_simulation(save_frames=False)
    plot_average_velocity(avg_velocities)
