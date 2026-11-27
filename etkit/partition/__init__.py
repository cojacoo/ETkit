"""Partitioning of ET: soil evaporation (E), transpiration (T), interception (Ei)."""

from .canopy import fao56_dual_kc, shuttleworth_wallace
from .interception import gash, rutter
from .surface import black, boesten_stroosnijder, kuzmin, ritchie, shokri_or
