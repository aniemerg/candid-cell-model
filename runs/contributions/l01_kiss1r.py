"""Compare PLC substrate depletion and IP3 production with fixed Gq.

Both surface complexes retain one extracellular KP54 and one KISS1R.
Only the ternary reserves GDP-loaded Gq. Active Gq and its hydrolysis
remain shared with other receptors. No inference of neuronal output.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KisspeptinCapture(NeurokininBCapture):
    source = (
        "Q969F8 PMID 11457843 PLC activation and PMID 38935498 "
        "KP54:KISS1R:Gq structure. Assume GDP-retaining recruitment "
        "before nucleotide exchange and continued peptide occupancy. "
        "Borrow TACR3 1/(U T) binding and exchange and 1/T escape."
    )


peptide, receptor, bound, ternary = states = tuple(cell.stock(cytosol, name, U) for name in
    ("outside_kp54", "surface_kiss1r", "kp54_kiss1r", "kp54_kiss1r_gq_gdp"))
parts: tuple[Component, ...] = (
    KisspeptinCapture(ligand=peptide, receptor=receptor, bound=bound, ternary=ternary,
                      inactive=resting, engaged=active, donor=gtp, displaced=gdp),
    Access(pool=receptor).named("kiss1r_access"),
    synthesis(receptor, 0 * U / T, source="Optional KISS1R-positive surface cohort."),
    degradation(receptor, 0.05 / T, source="Borrow QRFPR 20 T free surface lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
