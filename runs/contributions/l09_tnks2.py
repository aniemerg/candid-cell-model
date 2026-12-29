"""Q9H2K2. PMID 19759537 links both tankyrases to Axin stability
in mammalian cells. PMID 21799911 connects the modification to
RNF146-dependent disposal. Allow either enzyme to extend the other's
mono-ADP-ribose in the cytosolic cohort, with no extra Axin supply.
TNKS2 holds AXIN before modifying it, as TNKS1 does in l07_tnks
(R-HSA-3640862, PMID 19759537). Implemented without execution.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_tnks import AxinRibosylation, axin, mono, poly, nad, nicotinamide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecondTankyrase(AxinRibosylation):
    source = (
        "Q9H2K2. Borrow the TNKS1 binding values and 0.5/(U T) for "
        "each transfer on a held AXIN, assuming equal access per "
        "competent site and one NAD per ADPR."
    )


active = cell.stock(cytosol, "active_tnks2", U)
# One TNKS2 on one AXIN, before and after the first ADP-ribose.
held = cell.stock(cytosol, "tnks2_axin", U)
held_mono = cell.stock(cytosol, "tnks2_axin_mono_adpr", U)
parts: tuple[Component, ...] = (
    SecondTankyrase(enzyme=active, mobile=axin, held=held, held_first=held_mono, first=mono,
                    polymer=poly, substrate=nad, product=nicotinamide),
    Access(pool=mono).named("mono_adpr_axin_access"),
    # Active TNKS2 is drawn by AXIN binding, its first-order loss and self-marking
    # in l09_rnf146_tnks. One policy, here.
    Access(pool=active).named("l09b_active_tnks2_access"),
    synthesis(active, 0 * U / T, source="Optional cytosolic TNKS2 pulse."),
    degradation(active, 0.1 / T, source="Borrow TNKS1 effective 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U, held_mono: 0 * U}
