"""Follow tagged endothelial receptor beyond MYOF protection and CBL.

Compare membrane scission and KIAA0319 uptake with matched dynamin.
Retain the ubiquitin package and receptor phosphate through endosomal
arrival. Count the captured unit in neck totals and all three complexes
in EPN2. Recycle EPN2 separately from the resident EPN3 scaffold.
Stop before deubiquitination or lysosomal delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.contributions.l11_picalm import SnareSelection
from runs.contributions.l12_myof import tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EpnSelection(SnareSelection):
    source = (
        "O95208 PMIDs 28717225 and 23187125 endothelial epsin-dependent "
        "VEGFR2 trafficking. Assign EPN2 one ubiquitinated receptor "
        "without requiring isoform exclusivity. Borrow PICALM capture "
        "1/(U T), escape 0.5/T and unmasking 1/T."
    )


class EpnEntry(DirectSelection):
    source = (
        "Assume EPN2 acts as cargo selector at an existing mature pit. "
        "Use KIAA0319 1/(U T) capture, 0.5/T abort and 1/(U² T) "
        "scission, one effective dynamin GTP hydrolysis per departure."
    )


free, bound, captured, entered, inside = states = tuple(cell.stock(cytosol, name, U) for name in
    ("available_epn2", "epn2_ub_vegfr2", "neck_epn2_ub_vegfr2", "entered_epn2_ub_vegfr2",
     "endosomal_ub_marked_vegfr2"))
parts: tuple[Component, ...] = (
    EpnSelection(free=free, surface=tagged, bound=bound, internal=entered, ready=inside),
    EpnEntry(surface=bound, pit=neck, captured=captured, internal=entered, membrane=bud,
             patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
             donor=gtp, released=gdp, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Optional endothelial EPN2 cohort."),
    degradation(free, 0.05 / T, source="Borrow PICALM 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
