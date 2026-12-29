"""P81277. doi:10.1038/s41421-024-00724-6 resolves PrRP20
bound to PRLHR with Gq or Gi by cryo-EM. Select the Gq arm in
an expressing cell with available surface receptor. No ciliary
signaling or downstream pituitary secretion inferred.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_prlhr import surface
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrRP20Capture(NeurokininBCapture):
    source = (
        "Assume one amidated PrRP20 per receptor and a GDP-retaining "
        "Gq encounter. Borrow TACR3 association and exchange 1/(U T), "
        "release 1/T. Only free receptor enters TULP3 traffic during "
        "this pulse, an assumed partition by surface residence."
    )


peptide, bound, coupled = (cell.stock(cytosol, label, U) for label in (
    "outside_prrp20", "surface_prrp20_prlhr", "prrp20_prlhr_gnaq_gdp",
))
parts: tuple[Component, ...] = (
    PrRP20Capture(ligand=peptide, receptor=surface, bound=bound, ternary=coupled,
                  inactive=resting, engaged=active, donor=gtp, displaced=gdp),
    Access(pool=surface).named("surface_prlhr_access"),
)
# Compare PLC drive across PrRP20 inputs at fixed PRLHR delivery.
# Both bound states retain one ligand and receptor. Coupled holds GDP-Gq.
start: dict[Stock, Quantity] = {s: 0 * U for s in (peptide, bound, coupled)}
