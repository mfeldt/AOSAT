"""Select the array and FFT implementation used by AOSAT."""

import importlib.util
import logging

logger = logging.getLogger("aosat_logger")

if importlib.util.find_spec("cupy") is not None:
    import cupy as np

    logger.info("Using CuPy for array operations and FFTs (GPU backend).")
else:
    import numpy as np

    logger.info("Using NumPy for array operations and FFTs (CPU backend).")
