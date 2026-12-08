# -*- coding: utf-8 -*-
"""
Tidal analysis and prediction tool of Rijkswaterstaat
"""

from hatyan.analysis_prediction import *
from hatyan.astrog import *
from hatyan.components import *
from hatyan.deprecated import *
from hatyan.ddlpy_helpers import *
from hatyan.hatyan_core import *
from hatyan.timeseries import *
from hatyan.utils import close
from importlib.metadata import PackageNotFoundError, version


try:
    __version__ = version(__name__)
except PackageNotFoundError:
    # Package is not installed
    __version__ = "unknown"
