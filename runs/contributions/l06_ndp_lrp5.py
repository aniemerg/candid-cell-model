"""Q00604 PMID 15035989. Compare Axin retained and LRP6
available to WNT7A as surface LRP5 varies at matched Norrin.
Keep one Norrin dimer, two FZD4 chains and one LRP5 through
the retained state. Charge two ATP through dual marking and
retain one Axin through the short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l06_ndp as ligand
from runs.contributions.l06_cdk14 import ck1, axin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LrpFiveEngagement(ligand.NorrinPriming):
    source = (
        "PMID 24186977. Apply the l06_ndp LRP6 1/(U T) association, "
        "2 T residence and first GSK3B marking to LRP5 at equal "
        "access. Assume one productive coreceptor per FZD4 pair."
    )


class LrpFiveRetention(Component):
    source = (
        "PMID 11336703 LRP5 interaction with Axin. Extrapolate "
        "dual marking from doi:10.1038/nature04185, applying "
        "effective membrane CK1 and scaffold capture at 1/T at "
        "unit partners. Keep signaling complexes distinct from LRP6."
    )
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * primed * atp,
                 per_cycle=[move(1, primed, double), move(1, atp, adp)])
    capture = cycle(rate=binding * double * scaffold,
                    per_cycle=[move(1, double, retained), spend(1, scaffold)], publish_extent=True)


free, engaged, primed, double, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_lrp5", "norrin_fzd4_lrp5", "norrin_lrp5_primed", "norrin_lrp5_dual", "norrin_lrp5_axin",
))
parts: tuple[Component, ...] = (
    LrpFiveEngagement(ligand=ligand.pair, receptor=free, engaged=engaged,
                      kinase=ligand.client, product=primed, atp=ligand.atp_c, adp=ligand.adp_c),
    LrpFiveRetention(kinase=ck1, primed=primed, double=double, scaffold=axin, retained=retained,
                     atp=ligand.atp_c, adp=ligand.adp_c),
    Access(pool=free).named("surface_lrp5_access"),
    Access(pool=engaged).named("norrin_lrp5_access"),
    synthesis(free, 0 * U / T, source="Optional LRP5 surface cohort."),
    degradation(free, 0.1 / T, source="Assume free 10 T lifetime exceeds docking."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
