# Key Equations for the Finite-Element Green's Function Method

This document contains the LaTeX transcription of the key equations from Chang et al. (2006) for the AI agent to reference.

## 1. The Lippmann-Schwinger Equation

The core of the method is the Lippmann-Schwinger integral equation for the electric field $\Psi(\mathbf{r})$:

$$ \Psi(\mathbf{r}) = \Psi_0(\mathbf{r}) + \int_{Vol} \bar{\bar{\mathbf{G}}}(\mathbf{r}, \mathbf{r}') V(\mathbf{r}') \Psi(\mathbf{r}') d\mathbf{r}' $$

## 2. The Scattering Potential

The scattering potential $V(\mathbf{r})$ is defined as a tensor to account for Li's factorization rules:

$$ V(\mathbf{r}) = k_0^2 (\bar{\bar{\epsilon}}(\mathbf{r}) - \epsilon_{ref} \mathbf{I}) $$

## 3. The Dyadic Green's Function in Reciprocal Space (Weyl Expansion)

The Green's function is expanded as a superposition of plane waves:

$$ \bar{\bar{\mathbf{G}}}(\mathbf{r}, \mathbf{r}') = \frac{1}{(2\pi)^2} \int d\mathbf{k}_{\parallel} e^{i \mathbf{k}_{\parallel} \cdot (\boldsymbol{\rho} - \boldsymbol{\rho}')} \bar{\bar{\mathbf{g}}}(\mathbf{k}_{\parallel}, z, z') $$

## 4. Local Coordinate Frame Rotation

For each plane wave component $\mathbf{k}_n$, a local coordinate system $(x', y', z)$ is defined:

$$ \hat{x}' = \frac{k_x \hat{x} + k_y \hat{y}}{k_{\parallel}} $$
$$ \hat{y}' = \frac{-k_y \hat{x} + k_x \hat{y}}{k_{\parallel}} $$

## 5. Block-Diagonal Green's Tensor in Rotated Frame

In the rotated frame, the Green's tensor $\bar{\bar{\mathcal{G}}}$ becomes block-diagonal, decoupling TE and TM modes:

$$ \bar{\bar{\mathcal{G}}} = \begin{pmatrix} \mathcal{G}_{x'x'} & 0 & \mathcal{G}_{x'z} \\ 0 & \mathcal{G}_{y'y'} & 0 \\ \mathcal{G}_{zx'} & 0 & \mathcal{G}_{zz} \end{pmatrix} $$

## 6. Recursion Relations for Stratified Media

The generalized reflection coefficient for a multilayer stack is calculated recursively. For a layer $l$ bounded by interfaces at $z_l$ and $z_{l+1}$, the reflection coefficient $R_l$ looking down is given by:

$$ R_l = e^{-q_l d_l} (r_{l, l+1} + R_{l+1} e^{-2 q_{l+1} d_{l+1}}) (1 + r_{l,l+1}R_{l+1}e^{-2q_{l+1}d_{l+1}})^{-1} e^{-q_l d_l} $$

(Note: This is a more stable S-matrix form. The paper's original form is equivalent but can be less stable if implemented directly.)

The vertical wave vector $q_l$ is defined as:

$$ q_l = \sqrt{k_l^2 - k_{\parallel}^2} $$
where $k_l = k_0 \sqrt{\epsilon_l}$.

## 7. The Convolution Theorem for O(N log N) Acceleration

The matrix-vector product required by the iterative solver is a convolution in the spectral domain. Instead of an $O(N^2)$ matrix multiplication, it is implemented via FFTs:

$$ \text{Convolution}(\tilde{\mathbf{V}}, \tilde{\mathbf{E}}) \Leftrightarrow \text{FFT}^{-1}[\text{IFFT}[\tilde{\mathbf{V}}] \cdot \text{IFFT}[\tilde{\mathbf{E}}]] $$
