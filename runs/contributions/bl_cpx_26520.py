'Human Complex Portal CPX-26520, complex-9606.tsv line 1880. RUNX-CBFB transcription factor complex, RUNX3 variant. RUNX3 Q13761 x1, CBFB Q13951 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20483917, 11276260, 39696918.'

# A free RUNX3 chain and core-binding factor beta form an unliganded nuclear pair. Restrict
# this to an explicit soluble CBFB fraction, separate from implicit partners at occupied sites.
# The pair temporarily withholds RUNX3 from the existing EP300 route. Treat release before
# those encounters as an assumption. No requirement for release in vivo or promoter preference
# is inferred.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 20 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_26518 import right as right
from runs.contributions.l09_runx3 import client as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-26520, complex-9606.tsv line 1880. RUNX-CBFB transcription factor complex, RUNX3 variant. RUNX3 Q13761 x1, CBFB Q13951 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20483917, 11276260, 39696918. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.25 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_26520_runx3_cbfb", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_26520_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
