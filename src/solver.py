"""
Implements the iterative solver for the Lippmann-Schwinger equation.

This module provides a LinearOperator that represents the scattering operation
and a solver function that uses SciPy's iterative methods (QMR) to find the
total electric field.
"""

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres
from scipy.fft import fft2, ifft2, fftshift, ifftshift
from typing import Tuple

from src.structure import Grating

class LippmannSchwingerOperator(LinearOperator):
    """
    A SciPy LinearOperator that represents the action of the GV operator.

    The operator calculates the scattered field E_scat = G * V * E for a given
    field E. The operation is accelerated using FFTs for the in-plane convolution.
    """
    def __init__(self, grating: Grating, green_tensor: np.ndarray, V_potential: np.ndarray):
        """
        Initializes the Lippmann-Schwinger operator.

        Args:
            grating: The Grating object defining the geometry.
            green_tensor: The pre-computed 5D Green's function tensor
                          of shape (N_k, N_z, N_z, 3, 3).
            V_potential: The 3D scattering potential V(r) of shape (Nz, Ny, Nx).
        """
        self.grating = grating
        self.G = green_tensor
        self.V = V_potential

        self.Nz, self.Ny, self.Nx = self.grating.grid_shape
        self.N_k = self.G.shape[0]

        # The operator acts on flattened E-field vectors.
        self.size = 3 * self.Nz * self.Ny * self.Nx
        self.shape = (self.size, self.size)
        self.dtype = np.complex128

        if self.N_k != self.Ny * self.Nx:
            raise ValueError(
                f"Number of k-points in Green's tensor ({self.N_k}) does not match "
                f"the xy grid size ({self.Ny * self.Nx})."
            )

    def _matvec(self, x: np.ndarray) -> np.ndarray:
        """
        Performs the matrix-vector product y = (GV) @ x.
        """
        # 1. Reshape vector x into a physical field E(r) of shape (Nz, Ny, Nx, 3)
        E_r = x.reshape((self.Nz, self.Ny, self.Nx, 3))

        # 2. Calculate equivalent current J_eq = V * E in real space
        J_eq_r = self.V[:, :, :, np.newaxis] * E_r  # Shape: (Nz, Ny, Nx, 3)

        # 3. Transform J_eq to k-space using FFT.
        # Permute to (Nz, 3, Ny, Nx) for easier FFT along the last two axes.
        J_eq_r_permuted = np.transpose(J_eq_r, (0, 3, 1, 2))
        # Apply FFT and fftshift to center the zero frequency.
        J_eq_k = fftshift(fft2(J_eq_r_permuted, axes=(-2, -1)), axes=(-2, -1))
        # Flatten the k-space grid and permute for einsum: (N_k, Nz, 3)
        J_eq_k = J_eq_k.reshape((self.Nz, 3, self.N_k))
        J_eq_k = np.transpose(J_eq_k, (2, 0, 1))

        # 4. Apply the Green's function in k-space (tensor contraction)
        # E_scat(k, z) = sum over z' of G(k, z, z') @ J_eq(k, z')
        # G shape: (N_k, N_z, N_z, 3, 3), J_eq_k shape: (N_k, N_z, 3)
        E_scat_k = np.einsum('kzzpq,kzq->kzp', self.G, J_eq_k)

        # 5. Transform scattered field back to real space using IFFT
        # Permute back to grid format: (Nz, 3, N_k) -> (Nz, 3, Ny, Nx)
        E_scat_k = np.transpose(E_scat_k, (1, 2, 0))
        E_scat_k = E_scat_k.reshape((self.Nz, 3, self.Ny, self.Nx))
        # Apply ifftshift before IFFT.
        E_scat_r_permuted = ifft2(ifftshift(E_scat_k, axes=(-2, -1)), axes=(-2, -1))
        # Permute back to (Nz, Ny, Nx, 3)
        E_scat_r = np.transpose(E_scat_r_permuted, (0, 2, 3, 1))

        # 6. Flatten the result back to a 1D vector
        return E_scat_r.flatten()

def solve_lipmann_schwinger(
    incident_field: np.ndarray,
    operator: LippmannSchwingerOperator,
    **kwargs
) -> Tuple[np.ndarray, int]:
    """
    Solves the Lippmann-Schwinger equation (I - GV)E = E0 using GMRES.

    Args:
        incident_field: A 4D array for the incident field E0(r) of shape (Nz,Ny,Nx,3).
        operator: The LippmannSchwingerOperator instance representing GV.
        **kwargs: Additional keyword arguments to pass to scipy.sparse.linalg.gmres.

    Returns:
        A tuple containing:
        - The total electric field E(r) as a 4D numpy array.
        - The exit code from the GMRES solver.
    """
    # The equation is E = E0 + GVE, which we rewrite as (I - GV)E = E0.
    identity = LinearOperator(
        shape=operator.shape,
        matvec=lambda x: x,
        dtype=operator.dtype
    )
    system_operator = identity - operator

    b = incident_field.flatten()
    E_total_flat, exit_code = gmres(system_operator, b, **kwargs)

    if exit_code != 0:
        print(f"Warning: GMRES solver exited with non-zero code: {exit_code}")

    # Reshape the solution back to the physical 4D grid
    E_total = E_total_flat.reshape(incident_field.shape)

    return E_total, exit_code
