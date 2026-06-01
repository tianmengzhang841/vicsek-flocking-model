# Numerical Methods Notes

## Vicsek Model: Discretization

The velocity direction update is discretized as:

$$\theta_i^{n+1} = \text{atan2}\!\left(\sum_{j \in \mathcal{N}_i} \sin\theta_j^n,\ \sum_{j \in \mathcal{N}_i} \cos\theta_j^n\right) + \eta \cdot \xi$$

where $\xi \sim \mathcal{U}(-0.5, 0.5)$ is uniform random noise and $\mathcal{N}_i = \{j : \|\mathbf{x}_j - \mathbf{x}_i\| < r\}$ is the neighbor set.

Position update uses explicit Euler:

$$\mathbf{x}_i^{n+1} = \mathbf{x}_i^n + v_0 \begin{pmatrix} \cos\theta_i^{n+1} \\ \sin\theta_i^{n+1} \end{pmatrix} \Delta t, \quad \Delta t = 1$$

Periodic boundary conditions: $\mathbf{x} \leftarrow \mathbf{x} \mod L$

---

## Predator Force: Exponential Decay

The interaction force between predator (at $\mathbf{x}_P$) and prey $i$ (at $\mathbf{x}_i$):

$$F(d_{i,P}) = F_0 \exp(-\lambda d_{i,P}), \quad d_{i,P} = \|\mathbf{x}_i - \mathbf{x}_P\|$$

**Choice of exponential form:**
- $F \to F_0$ as $d \to 0$: maximum effect at contact
- $F \to 0$ as $d \to \infty$: no long-range interaction
- Decay rate $\lambda$ controls the effective interaction radius $a \approx 1/\lambda$

**Direction update under predator influence:**

Let $\theta_{i,P}$ be the direction **away** from the predator:

$$\theta_{i,P} = \text{atan2}(x_i^{(y)} - x_P^{(y)},\ x_i^{(x)} - x_P^{(x)})$$

The new direction blends flocking alignment with escape:

$$\Delta\theta = \frac{F(d_{i,P})}{F_0}\bigl(\theta_{i,P} - \theta_i\bigr)$$

When $d \to 0$: $\Delta\theta \approx \theta_{i,P} - \theta_i$ (full escape)  
When $d \to \infty$: $\Delta\theta \approx 0$ (no predator effect)

---

## Ising Model: Metropolis Algorithm

Lattice: $L \times L$ spins $s_{i,j} \in \{-1, +1\}$, periodic boundary conditions.

Hamiltonian (nearest-neighbor coupling, $J=1$):

$$H = -J \sum_{\langle i,j \rangle} s_i s_j$$

Energy change for flipping spin $(i,j)$:

$$\Delta E = 2 s_{i,j} \bigl(s_{i+1,j} + s_{i-1,j} + s_{i,j+1} + s_{i,j-1}\bigr)$$

Accept flip with probability:

$$P(\text{accept}) = \min\!\left(1,\ e^{-\Delta E / T}\right)$$

Order parameter (normalized magnetization):

$$m = \frac{|\sum_{i,j} s_{i,j}|}{L^2} \in [0, 1]$$

Critical temperature (exact, 2D): $T_c = 2/\ln(1 + \sqrt{2}) \approx 2.269$

---

## Phase Transition Analogy

| | Vicsek | Ising |
|---|---|---|
| Degrees of freedom | Velocity angles $\theta_i$ | Spins $s_{i,j}$ |
| Control parameter | Noise $\eta$ | Temperature $T$ |
| Order parameter | $\varphi = \|\langle \mathbf{v} \rangle\| / v_0$ | $m = \|\langle s \rangle\|$ |
| Ordered phase | $\eta \to 0$: aligned flock | $T \to 0$: ferromagnet |
| Disordered phase | $\eta \to \infty$: random motion | $T \to \infty$: paramagnet |
| Transition type | Continuous (2nd order) | Continuous (2nd order) |
