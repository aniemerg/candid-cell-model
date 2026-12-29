"""Compare PX-RICS cargo licensing at matched mobile GABARAP with
varying free satellite capacity. Count one GABARAP and one PCM1
opportunity per occupied site. Keep lysosomal conjugates separate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_kif5a import adaptor
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteReserve(SkaPairing):
    source = (
        "PMID 28712572, PCM1 LIR-mediated pericentriolar recruitment "
        "of GABARAP. Consider initial partition before MIB1-mediated "
        "turnover. Assume satellite-bound adaptor is inaccessible to "
        "other carriers. Borrow PCM1 competition scales 1/(U T) capture "
        "and 2 T dwell, with shared satellite capacity independent of "
        "individual motif identity."
    )


held = cell.stock(cytosol, "pcm1_retained_gabarap", U)
parts: tuple[Component, ...] = (
    SatelliteReserve(first=slots, second=adaptor, pair=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}
