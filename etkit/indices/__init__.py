"""Drought indices."""

from .combined import CDI_CLASSES, cdi, compute_cdi, dekadal, dekadal_anomaly, msdi, percentile_cdi
from .drought import (
    compute_scpdsi,
    compute_spei,
    compute_spi,
    palmer_water_balance,
    scpdsi,
    scpdsi_from_mm,
    spei,
    spi,
)
from .simple import aridity_index, eddi, edi, esi, events, rdi, standardized
