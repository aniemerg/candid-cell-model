"""R-HSA-1605428. Human ESRRA promoter study PMID 14978033
in HeLa cells supports joint ERRalpha and PGC-1alpha activity
and dependence on response element dosage. Use a single effective
promoter unit. Assume the same eligible PGC-1alpha form as TFAM.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l03_atp5b_promoter import RespiratoryTarget
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pgc1a import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ErrInduction(RespiratoryTarget):
    source = (
        "Assume one ERRalpha equivalent with one coactivator per "
        "locus, ignoring cooperative occupancy. Borrow ATP5B promoter "
        "rates and a one T delay for receptor nuclear import. "
        "Model induced expression only, starting from basal receptor."
    )


receptor = cell.stock(nucleus, "available_esrra", U)
locus = cell.stock(nucleus, "esrra_promoter", U)
bound = cell.stock(nucleus, "esrra_promoter_erralpha_pgc1a", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "esrra_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    ErrInduction(factor=receptor, coactivator=product, locus=locus, bound=bound,
                 message=message, precursor=precursor, imported=receptor),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_esrra"),
    tr.MessageDecay(message=message, inactive=inactive).named("esrra_decay"),
    Access(pool=receptor).named("esrra_access"),
    degradation(receptor, 0.05 / T, source="Assume 20 T free nuclear lifetime and protection on DNA."),
)
# Supply accessible loci for a promoter pulse. Each occupied locus
# withholds one PGC-1alpha from TFAM until reset. Count nuclear
# receptor as free plus bound, with translation replenishing losses.
start: dict[Stock, Quantity] = {
    receptor: 1 * U, locus: 0 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U,
    engaged: 0 * U, precursor: 0 * U,
}
