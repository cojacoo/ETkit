"""ET-based drought indices."""

from .drought import (
    compute_scpdsi,
    compute_spei,
    compute_spi,
    scpdsi,
    scpdsi_from_mm,
    spei,
    spi,
)
from .simple import aridity_index, eddi, esi, rdi
