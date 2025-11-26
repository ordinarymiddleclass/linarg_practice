"""
Unit test for the Green's function module.
Validates the calculated reflection coefficients against the analytical
Fresnel equations for a single interface.
"""

import unittest
import numpy as np

from src.structure import Layer, Grating
from src.green_function import GreenTensor

class TestFresnelCoefficients(unittest.TestCase):

    def setUp(self):
        """Set up a simple test case: Air on Silicon interface."""
        self.wavelength = 633e-9
        self.k0 = 2 * np.pi / self.wavelength

        self.layers = [
            Layer(material="air", thickness=1e-9),      # Superstrate (thin but not zero)
            Layer(material="silicon", thickness=1e-9) # Substrate
        ]

        self.grating = Grating(
            layers=self.layers,
            grid_shape=(10, 10, 10),
            periodicity=(1e-6, 1e-6)
        )

        incident_angles_deg = np.linspace(0, 89, 90)
        self.incident_angles_rad = np.deg2rad(incident_angles_deg)

        from src.materials import get_permittivity
        self.n1 = np.sqrt(get_permittivity("air"))
        self.n2 = np.sqrt(get_permittivity("silicon"))

        k_magnitude = self.k0 * self.n1
        kx = k_magnitude * np.sin(self.incident_angles_rad)
        ky = np.zeros_like(kx)
        self.k_parallel = np.vstack((kx, ky)).T


    def test_reflection_coefficients(self):
        """
        Compare the GreenTensor's reflection coeffs with analytical Fresnel's equations.
        """
        # --- 1. Analytical Calculation (Fresnel Equations) ---
        cos_theta1 = np.cos(self.incident_angles_rad)
        sin_theta2_sq = (self.n1 / self.n2)**2 * np.sin(self.incident_angles_rad)**2
        cos_theta2 = np.sqrt(1 - sin_theta2_sq.astype(np.complex128))

        r_te_analytical = (self.n1 * cos_theta1 - self.n2 * cos_theta2) / \
                          (self.n1 * cos_theta1 + self.n2 * cos_theta2)

        r_tm_analytical = (self.n2 * cos_theta1 - self.n1 * cos_theta2) / \
                          (self.n2 * cos_theta1 + self.n1 * cos_theta2)


        # --- 2. Numerical Calculation (using GreenTensor's internal method) ---
        gt = GreenTensor(self.grating, self.k0, self.k_parallel)

        # This now directly tests the recursive calculation method.
        # R_down["TE/TM"][:, 0] corresponds to the reflection at the interface
        # between layer 0 (air) and layer 1 (silicon).
        R_down = gt._calculate_reflection_coeffs_down()
        r_te_numerical = R_down["TE"][:, 0]
        r_tm_numerical = R_down["TM"][:, 0]


        # --- 3. Comparison ---
        np.testing.assert_allclose(
            r_te_numerical,
            r_te_analytical,
            rtol=1e-9,
            atol=1e-9,
            err_msg="TE reflection coefficient from recursive method does not match analytical."
        )

        np.testing.assert_allclose(
            r_tm_numerical,
            r_tm_analytical,
            rtol=1e-9,
            atol=1e-9,
            err_msg="TM reflection coefficient from recursive method does not match analytical."
        )

if __name__ == '__main__':
    unittest.main()
