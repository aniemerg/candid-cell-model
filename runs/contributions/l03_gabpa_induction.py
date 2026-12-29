"""R-HSA-1592234. Mootha et al. PNAS 2004 Fig 2C, C2C12
Gabpa reporter. Transfer the GABP positive feedback branch to
a conditional human muscle-like cohort. No inference of a direct
PGC-1alpha DNA interaction. Use existing GABP dimer occupancy
and phosphorylated coactivator as an effective joint input.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_atp5b_promoter import RespiratoryTarget
from runs.contributions.l03_gabp import alpha, dimer
from runs.contributions.l10_pgc1a import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GabpaInduction(RespiratoryTarget):
    source = (
        "Assume one GABP dimer and one coactivator per responsive "
        "site. Borrow ATP5B encounter and reset scales with one T "
        "nuclear entry. No basal transcription in this increment."
    )


locus = cell.stock(nucleus, "gabpa_promoter", U)
bound = cell.stock(nucleus, "gabpa_gabp_pgc1a", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "gabpa_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    GabpaInduction(factor=dimer, coactivator=product, locus=locus, bound=bound,
                   message=message, precursor=precursor, imported=alpha),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_gabpa"),
    tr.MessageDecay(message=message, inactive=inactive).named("gabpa_decay"),
)
# Supply initial dimer and open loci. Each occupied promoter
# diverts a dimer from TFAM. New alpha can restore dimer supply
# only while free beta remains. Count bound dimers in both totals.
start: dict[Stock, Quantity] = {
    locus: 0 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
