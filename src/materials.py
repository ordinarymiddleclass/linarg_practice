"""
Defines material properties, specifically permittivity.
"""
from typing import Dict, Union

# A simple dictionary mapping material names to their complex permittivity.
# Epsilon = n^2, where n is the complex refractive index.
# For simplicity, we'll use scalar, non-dispersive materials for now.

MATERIALS: Dict[str, Union[float, complex]] = {
    "vacuum": 1.0,
    "silicon": 11.7 + 0.0j,
    "silicon_dioxide": 3.9 + 0.0j,
    "photoresist": 1.7**2 + 0.0j, # n_resist = 1.7
    "air": 1.0,
}

def get_permittivity(name: str) -> Union[float, complex]:
    """
    Retrieves the permittivity of a material by name.
    """
    if name.lower() not in MATERIALS:
        raise ValueError(f"Material '{name}' not found in the database.")
    return MATERIALS[name.lower()]
