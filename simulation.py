"""
Main simulation script to run the computational electromagnetics solver.

This script orchestrates the entire process:
1. Sets up the physical problem (geometry, materials, incident wave).
2. Pre-computes the Green's function tensor for the background.
3. Defines the scattering potential for the grating feature.
4. Initializes and runs the iterative Lippmann-Schwinger solver.
5. Prints the results.
"""
import numpy as np
import time

from src.structure import Layer, Grating
from src.green_function import GreenTensor
from src.solver import LippmannSchwingerOperator, solve_lipmann_schwinger

def run_simulation():
    """Main function to run a single EM simulation."""
    print("--- Starting Computational Electromagnetics Simulation ---")

    # 1. Define Simulation Parameters
    # ---------------------------------
    wavelength = 500e-9  # 500 nm light
    k0 = 2 * np.pi / wavelength

    # Grating and Grid Parameters
    periodicity = (400e-9, 400e-9)
    grid_shape = (16, 16, 16)  # (Nz, Ny, Nx) - Keep small for a quick test
    Nz, Ny, Nx = grid_shape

    # Layer stack definition
    layers = [
        Layer(material="air", thickness=100e-9),
        Layer(material="photoresist", thickness=200e-9), # Grating layer
        Layer(material="silicon", thickness=0) # Substrate
    ]

    # Grating feature definition
    grating_layer_index = 1
    grating_material = "silicon" # A silicon line inside the photoresist
    feature_dims = (200e-9, 200e-9) # width_y, width_x

    # Incident wave parameters (normal incidence)
    theta_inc = 0.0 # degrees
    phi_inc = 0.0   # degrees

    print(f"Grid: {grid_shape}, Wavelength: {wavelength*1e9:.1f} nm")

    # 2. Set up Geometry and Potentials
    # ----------------------------------
    t0 = time.time()
    grating = Grating(layers=layers, grid_shape=grid_shape, periodicity=periodicity)

    # Get full 3D permittivity and 1D background permittivity
    eps_r = grating.get_permittivity_profile(grating_layer_index, grating_material, feature_dims)
    eps_bg_1d = grating.get_background_permittivity()
    eps_bg_3d = np.tile(eps_bg_1d[:, np.newaxis, np.newaxis], (1, Ny, Nx))

    # Calculate the scattering potential V(r)
    # V = k₀² (ε(r) - ε_background)
    V_potential = k0**2 * (eps_r - eps_bg_3d)
    print(f"Geometry and potential setup complete in {time.time() - t0:.2f} s")

    # 3. Define k-space grid and Incident Field
    # -----------------------------------------
    # Create the grid of reciprocal lattice vectors (k_parallel)
    kx_vec = 2 * np.pi / periodicity[1] * np.fft.fftshift(np.fft.fftfreq(Nx))
    ky_vec = 2 * np.pi / periodicity[0] * np.fft.fftshift(np.fft.fftfreq(Ny))
    kx_grid, ky_grid = np.meshgrid(kx_vec, ky_vec)
    k_parallel = np.vstack((kx_grid.ravel(), ky_grid.ravel())).T

    # Define the incident plane wave E₀(r)
    # For normal incidence, k_inc = (0, 0, k0). Let's assume x-polarization.
    E0_amplitude = np.array([1.0, 0.0, 0.0]) # X-polarized light

    incident_field = np.zeros((Nz, Ny, Nx, 3), dtype=np.complex128)
    z_coords = grating.z_coords

    # Calculate kz in the top layer (air)
    from src.materials import get_permittivity
    eps_air = get_permittivity('air')
    kz_inc = np.sqrt(k0**2 * eps_air).real # Assuming normal incidence kx=ky=0

    # E₀(r) = E_vec * exp(i * k_z * z)
    propagator = np.exp(1j * kz_inc * z_coords)
    incident_field = np.einsum('z,i->zi', propagator, E0_amplitude) # Propagating wave
    # Expand to the full 3D grid
    incident_field = np.tile(incident_field[:, np.newaxis, np.newaxis, :], (1, Ny, Nx, 1))

    # 4. Pre-compute the Green's Tensor
    # -----------------------------------
    t0 = time.time()
    green_tensor_calculator = GreenTensor(grating, k0, k_parallel)
    # NOTE: Using the placeholder tensor for this simulation.
    G_tensor = green_tensor_calculator.build_tensor()
    print(f"Green's tensor pre-computation complete in {time.time() - t0:.2f} s")

    # 5. Initialize and Run the Solver
    # --------------------------------
    t0 = time.time()
    ls_operator = LippmannSchwingerOperator(grating, G_tensor, V_potential)

    print("Starting iterative QMR solver...")
    E_total, exit_code = solve_lipmann_schwinger(
        incident_field=incident_field,
        operator=ls_operator,
        atol=1e-4,      # Solver tolerance
        maxiter=100    # Max iterations
    )
    print(f"Solver finished in {time.time() - t0:.2f} s with exit code {exit_code}")

    # 6. Results
    # -----------
    # For this example, just confirm the simulation ran.
    # A real simulation would calculate diffraction efficiencies from E_total.
    if exit_code == 0:
        print("--- Simulation Completed Successfully! ---")
        print(f"The total electric field has shape: {E_total.shape}")
        # print(f"Mean E-field magnitude: {np.mean(np.abs(E_total))}")
    else:
        print("--- Simulation Failed: Solver did not converge. ---")


if __name__ == '__main__':
    run_simulation()
