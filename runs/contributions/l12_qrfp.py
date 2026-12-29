"""Reactome R-HSA-389424, P83859 and doi:10.1038/s41467-024-49030-5
support mature QRFP binding human GPR103 and a Gq ternary complex.
Compare PLC drive at fixed Gq with and without extracellular QRFP.
Both complexes count toward ligand and receptor totals. Coupled also
contains one resting Gq and its GDP. Use TACR3 surface indexing.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class QrfpCapture(NeurokininBCapture):
    source = (
        "Borrow TACR3 ordered recruitment at 1/(U T), release at 1/T "
        "and productive exchange at 1/(U T). Assume extracellular "
        "amidated QRFP remains bound across Gq release."
    )


peptide, receptor, bound, coupled = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("outside_qrfp43", "surface_qrfpr", "qrfp_qrfpr", "qrfp_qrfpr_gnaq_gdp")
)
parts: tuple[Component, ...] = (
    QrfpCapture(ligand=peptide, receptor=receptor, bound=bound, ternary=coupled,
                inactive=resting, engaged=active, donor=gtp, displaced=gdp),
    Access(pool=receptor).named("free_qrfpr_access"),
    synthesis(receptor, 0 * U / T, source="Conditional delivery in QRFP-responsive cells."),
    degradation(receptor, 0.05 / T, source="Assume free receptor lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
