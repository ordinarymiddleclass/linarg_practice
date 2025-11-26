"""
Defines the geometrical structure of the simulation, including the layer stack
and the 3D grating permittivity profile.
"""
import numpy as np
from dataclasses import dataclass
from typing import List, Tuple

from src.materials import get_permittivity

@dataclass
class Layer:
    """Represents a single layer in the stratified medium."""
    material: str
    thickness: float  # in meters

class Grating:
    """
    Defines the 3D grating structure, including the layer stack and the
    in-plane permittivity profile. It creates the 3D grid and the
    scattering potential V(r).
    """
    def __init__(
        self,
        layers: List[Layer],
        grid_shape: Tuple[int, int, int],  # (Nz, Ny, Nx)
        periodicity: Tuple[float, float],  # (period_y, period_x) in meters
    ):
        """
        Initializes the Grating structure.

        Args:
            layers: A list of Layer objects defining the stratified medium.
            grid_shape: The number of grid points in (z, y, x).
            periodicity: The periodicity of the grating in (y, x).
        """
        self.layers = layers
        self.grid_shape = grid_shape
        self.periodicity = periodicity
        self.total_thickness = sum(layer.thickness for layer in self.layers)
        self.z_coords = np.linspace(0, self.total_thickness, self.grid_shape[0], endpoint=False)

    def get_background_permittivity(self) -> np.ndarray:
        """
        Returns a 1D array of the background permittivity at each z-coordinate.
        This represents the permittivity of the stratified medium *without* the grating.
        """
        eps_bg = np.zeros(self.grid_shape[0], dtype=np.complex128)
        current_z = 0.0
        for layer in self.layers:
            layer_bottom = current_z + layer.thickness
            # Find all z-coordinates that fall within the current layer
            mask = (self.z_coords >= current_z) & (self.z_coords < layer_bottom)
            eps_bg[mask] = get_permittivity(layer.material)
            current_z = layer_bottom
        return eps_bg

    def get_permittivity_profile(
        self,
        grating_layer_index: int,
        grating_material: str,
        feature_dims: Tuple[float, float]  # (width_y, width_x)
    ) -> np.ndarray:
        """
        Constructs the full 3D permittivity profile ε(x, y, z) for the grating.

        Args:
            grating_layer_index: The index of the layer containing the grating feature.
            grating_material: The material of the grating feature.
            feature_dims: The (width_y, width_x) of the rectangular grating feature.

        Returns:
            A 3D numpy array of shape (Nz, Ny, Nx) representing the complex
            permittivity at each point in the grid.
        """
        Nz, Ny, Nx = self.grid_shape
        period_y, period_x = self.periodicity
        width_y, width_x = feature_dims

        # Create the spatial coordinates for the grid
        x = np.linspace(-period_x / 2, period_x / 2, Nx, endpoint=False)
        y = np.linspace(-period_y / 2, period_y / 2, Ny, endpoint=False)
        xx, yy = np.meshgrid(x, y)

        # Get the 1D background permittivity and expand it to a 3D grid
        eps_bg_1d = self.get_background_permittivity()
        eps_3d = np.tile(eps_bg_1d[:, np.newaxis, np.newaxis], (1, Ny, Nx))

        # Define the grating region in the x-y plane (a simple rectangle)
        grating_mask_xy = (np.abs(xx) < width_x / 2) & (np.abs(yy) < width_y / 2)

        # Define the grating region in the z direction
        z_start = sum(l.thickness for l in self.layers[:grating_layer_index])
        z_end = z_start + self.layers[grating_layer_index].thickness
        grating_mask_z = (self.z_coords >= z_start) & (self.z_coords < z_end)

        # Apply the grating material's permittivity to the feature region
        z_indices = np.where(grating_mask_z)[0]
        for z_idx in z_indices:
            eps_3d[z_idx, grating_mask_xy] = get_permittivity(grating_material)

        return eps_3d
