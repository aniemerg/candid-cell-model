"""Compare MMP14 delivery and IGF1R ligand availability at matched
Golgi FURIN and increasing proMMP11. Count one FURIN per held precursor
and one prodomain per completed maturation. Each carrier cleavage
releases one IGF1 and one pair of IGFBP1 fragments.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_igfbp1 import held, released
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l06_tysnd1 import MatrixProcessing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class StromelysinMaturation(MatrixProcessing):
    source = (
        "R-HSA-1602484 PMIDs 7746327 and 8645182. Select Golgi "
        "FURIN, assuming one productive encounter per proMMP11, "
        "1 T at unit inputs and 2 T cleavage as for MMP14. Assume "
        "soluble secretion over the common 2 T dispatch time."
    )


class CarrierCleavage(Component):
    source = (
        "PMID 9325295 human stromelysin-3 cleavage of IGFBP1 and "
        "loss of IGF1 binding. Model the unmarked occupied subset "
        "only. Assume rapid release with buffered water and metals. "
        "Match the basal IGFBP1 dissociation hazard at unit enzyme."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    pieces: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * T), nonnegative=True)
    release = cycle(rate=activity * enzyme * occupied,
                    per_cycle=[move(1, occupied, pieces), form(1, ligand)], publish_extent=True)


precursor, bound, mature, peptide, active, fragments = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "golgi_pro_mmp11", "golgi_furin_pro_mmp11", "golgi_mature_mmp11", "golgi_mmp11_prodomain",
        "extracellular_active_mmp11", "outside_igfbp1_fragment_pair",
    )
)
parts: tuple[Component, ...] = (
    StromelysinMaturation(enzyme=furin, precursor=precursor, held=bound, mature=mature,
                          peptide=peptide, turnover=0.5 / T),
    SurfaceDelivery(arrived=mature, exposed=active).named("mmp11_secretion"),
    CarrierCleavage(enzyme=active, occupied=held, ligand=released, pieces=fragments),
    Access(pool=held).named("igf1_igfbp1_access"),
    degradation(active, 0.05 / T, source="Borrow 20 T extracellular MMP2 residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
