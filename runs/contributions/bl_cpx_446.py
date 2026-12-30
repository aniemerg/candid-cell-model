'Human Complex Portal CPX-446, complex-9606.tsv line 135. CERF chromatin remodelling complex, SMARCA1 variant. SMARCA1 P28370-1 x1, CECR2 Q9BXF3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 15640247.'

# Use SNF2L P28370-1 as the accessible SMARCA1 form in the NURF precursor pool. This CERF
# variant has physical contact evidence. The free subunit isoform is assumed.
# Occupancy withdraws motor from NURF assembly and CECR2 from SMARCA5. Track only the
# reversible remodeler assembly. No activity on a chromatin target is inferred.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 10 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_25738 import right as right
from runs.contributions.l07_bacc1 import motor as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-446, complex-9606.tsv line 135. CERF chromatin remodelling complex, SMARCA1 variant. SMARCA1 P28370-1 x1, CECR2 Q9BXF3 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 15640247. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_446_smarca1_cecr2", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_446_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
