"""P10600. Compare decorin occupancy and SMAD2 input under
SPSB1 turnover at matched mature ligand. Free TGFBR2 retains
the existing ligand-permissive background. Bound receptors are
temporarily excluded from that route and from SPSB1. Count one
dimer and two type II chains per bound unit. Model one transient
type I encounter at a time, releasing one primed chain per ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
# Last isoform in l02_slrp_tgfb is TGFB3.
from runs.contributions.l02_slrp_tgfb import ligand
from runs.contributions.l09_spsb1 import kinase, resting, active, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaThreePair(Component):
    source = (
        "doi:10.1038/nsb766 human TGF-beta3 dimer binds two "
        "TGFBR2 ectodomains. Assume cooperative pair recruitment "
        "at activin-like 1/T at unit inputs and 2 T retention. "
        "Borrow l09_spsb1 effective ALK5 priming 1/(U² T) per "
        "accessible type II chain. Both chains remain catalytically "
        "available and protection from tagging is an assumption."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=binding * ligand * receptor * receptor,
                     per_cycle=[move(1, ligand, bound), spend(2, receptor)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, ligand), form(2, receptor)])
    activate = cycle(rate=2 * activity * bound * target * atp,
                     per_cycle=[move(1, target, primed), move(1, atp, adp)], publish_extent=True)


bound = cell.stock(cytosol, "tgfb3_two_tgfbr2", U)
parts: tuple[Component, ...] = (
    Access(pool=kinase).named("surface_tgfbr2_access"),
    BetaThreePair(ligand=ligand, receptor=kinase, bound=bound, target=resting, primed=active,
                  atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
