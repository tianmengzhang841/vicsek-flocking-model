# Vicsek Flocking Model with Predator-Prey Dynamics

A Python implementation of the **Vicsek model** for collective motion, extended with **predator-prey interaction dynamics** and compared against the **Ising model** phase transition.

> **Author:** Tianmeng Zhang  
> **Affiliation:** Technion – Israel Institute of Technology, MSc Materials Science & Engineering  
> **Course project** | August 2024

---

## Overview

This project replicates and extends the seminal Vicsek et al. (1995) model of collective motion in self-propelled particle systems. The core physical question: *how does a flock of birds self-organize — and how does a predator disrupt or enhance that organization?*

### What's implemented

| Module | Description |
|--------|-------------|
| `vicsek_predator.py` | Full Vicsek model + predator-prey dynamics with exponential force decay |
| `phase_transition.py` | Reproduces Vicsek Fig 2(a)(b); Ising model comparison |

---

## Physics

### 1. Vicsek Model (collective motion)

Each agent $i$ updates its direction by aligning with neighbors within radius $r$, plus a noise term:

$$\theta_i(t+1) = \langle \theta(t) \rangle_r + \Delta\theta, \quad \Delta\theta \in \left[-\frac{\eta}{2}, \frac{\eta}{2}\right]$$

Position update:

$$\mathbf{x}_i(t+1) = \mathbf{x}_i(t) + v_i(t)\,\Delta t$$

The order parameter (average normalized velocity) measures global alignment:

$$\varphi = \frac{1}{Nv_0} \left| \sum_i \mathbf{v}_i \right| \in [0, 1]$$

### 2. Predator-Prey Interaction

The predator exerts a repulsive force on nearby prey that **decays exponentially** with distance:

$$F(d_{i,P}) = F_0 \cdot \exp(-\lambda \, d_{i,P})$$

Prey escape direction and speed update:

$$\theta_i(t+1) = \theta_i(t) + \frac{F(d_{i,P})}{F_0}\left(\theta_{i,P}(t) - \theta_i(t)\right)$$
$$v_i(t+1) = v_0 + F(d_{i,P})$$

where $\theta_{i,P}$ is the direction **away** from the predator. The predator tracks the flock's mean direction:

$$\theta_P(t+1) = \frac{1}{N_\text{birds}} \sum_i \theta_i(t)$$

### 3. Vicsek ↔ Ising Analogy

Both models exhibit a continuous order-disorder phase transition:

| Model | Control parameter | Order parameter |
|-------|------------------|----------------|
| Vicsek | Noise $\eta$ | Average velocity $\varphi$ |
| Ising | Temperature $T$ | Magnetization $\|M\|$ |

---

## Key Results

### Phase transition: order parameter vs. noise
At low noise, agents align into a coherent flock ($\varphi \to 1$). Increasing noise drives a sharp transition to disorder ($\varphi \to 0$). Larger systems show sharper transitions — consistent with Vicsek et al. (1995).

### Effect of predator interaction radius
- **Small radius** ($a=2.0$): prey scatter locally, disperse moderately
- **Large radius** ($a=5.0$): prey disperse widely; flock cohesion increases further from predator

### Predator enhances flocking
Introducing a predator with an effective radius raises the maximum average velocity from ~0.9 (no predator) to ~0.95 — the threat acts like *reduced noise*, improving alignment. Beyond a threshold radius, further increase has no additional effect.

---

## Installation & Usage

```bash
git clone https://github.com/YOUR_USERNAME/vicsek-flocking-model.git
cd vicsek-flocking-model
pip install numpy matplotlib
```

**Run predator-prey simulation:**
```bash
python src/vicsek_predator.py
# Outputs: results/avg_velocity.png
```

**Reproduce Vicsek Fig 2 + Ising comparison:**
```bash
python src/phase_transition.py
# Outputs: results/vicsek_fig2.png
#          results/phase_transition_comparison.png
```

**Save animation frames:**
```python
from src.vicsek_predator import run_simulation
run_simulation(save_frames=True, output_folder="frames")
```

---

## Parameters

| Parameter | Symbol | Default | Description |
|-----------|--------|---------|-------------|
| `N` | $N$ | 100 | Number of prey agents |
| `L` | $L$ | 10.0 | Domain size |
| `eta` | $\eta$ | 0.5 | Noise amplitude |
| `v0` | $v_0$ | 0.03 | Base speed |
| `r` | $r$ | 1.0 | Alignment interaction radius |
| `F_0` | $F_0$ | 0.02 | Maximum predator force |
| `lambda_decay` | $\lambda$ | 0.1 | Force decay rate |
| `predator_influence_distance` | $a$ | 2.0 | Predator effective radius |

---

## Project Structure

```
vicsek-flocking-model/
├── src/
│   ├── vicsek_predator.py      # Main simulation: flocking + predator
│   └── phase_transition.py     # Vicsek Fig 2 reproduction + Ising comparison
├── results/                    # Generated figures (auto-created)
├── docs/
│   └── numerical_methods.md    # Derivation notes
├── requirements.txt
└── README.md
```

---

## Connection to My Research

This project shares the same computational foundation as my MSc thesis work at Technion, where I implement phase-field solvers (Cahn-Hilliard, Allen-Cahn, PFC equations) in C with MPI parallelization. Both involve:

- Discretizing PDEs / equations of motion on a spatial domain
- Identifying emergent order parameters and phase transitions
- Tuning control parameters (noise, temperature, chemical potential) to characterize system behavior

---

## Reference

Vicsek, T., Czirók, A., Ben-Jacob, E., Cohen, I., Shochet, O. (1995). Novel Type of Phase Transition in a System of Self-Driven Particles. *Physical Review Letters*, 75(6), 1226–1229.
