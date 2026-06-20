"""ALGADRON hyperspectral analysis package.

A compact, dependency-light implementation of the unsupervised intertidal
macroalgae mapping framework: streaming ENVI BIP I/O, the minimum noise
fraction transform, a radiometric index stack, and VCA + FCLS spectral
unmixing. See the manuscript (../manuscript/) for the methodology.
"""

from .io import EnviCube, open_cube
from .mnf import MnfModel, fit_mnf
from .indices import INDEX_DEFINITIONS, compute_indices
from .unmixing import vca, fcls

__all__ = [
    "EnviCube",
    "open_cube",
    "MnfModel",
    "fit_mnf",
    "INDEX_DEFINITIONS",
    "compute_indices",
    "vca",
    "fcls",
]

__version__ = "1.0.0"
