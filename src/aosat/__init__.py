# -*- coding: utf-8 -*-
try:
    from importlib.metadata import version, PackageNotFoundError
except ImportError:  # Python < 3.8
    from importlib_metadata import version, PackageNotFoundError

try:
    __version__ = version(__name__)
except PackageNotFoundError:
    __version__ = 'unknown'
finally:
    del version, PackageNotFoundError

__all__ = ["aosat_cfg","frameserver","analyze","analyzers_"]

#import aosat_cfg

import logging, logging.config




from . import aosat_cfg

repdict = aosat_cfg.configure(None)
aosat_cfg.configureLogging(repdict)
logger = logging.getLogger('aosat_logger')
logger.debug('Completed configuring logger()!')

from . import frameserver
from . import analyze
