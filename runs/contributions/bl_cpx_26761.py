'Human Complex Portal CPX-26761, complex-9606.tsv line 2008. RAN-RANGRF, nuclear-protein import complex. RAN P62826 x1, RANGRF Q9HD47 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 10811801, 11290418, 29040603.'

# Model the initial contact of MOG1 with nuclear Ran-GTP. Assume rapid exchange of free MOG1
# with its cytosolic fraction. Bound MOG1 is unavailable for its ER cargo contact and bound
# Ran-GTP is unavailable for exportin assembly.
# Keep one nucleotide with each bound Ran and restore Ran-GTP on separation. This branch
# truncates the contact before any nucleotide release or exchange. It describes competition
# over that interval only.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 6.67 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_rangrf import adapter as right
from runs.contributions.l05_xpot import ran_gtp as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-26761, complex-9606.tsv line 2008. RAN-RANGRF, nuclear-protein import complex. RAN P62826 x1, RANGRF Q9HD47 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 10811801, 11290418, 29040603. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.6 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_26761_ran_rangrf", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_26761_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
