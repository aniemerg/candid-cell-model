"""P37108. PMID 25697503, human Alu RNP studies in cell-free translation.
The RNA delivers SRP9/14 to 40S and can leave. Assume the reserved
60S remains with this inactive equivalent, as in l05_readiness.
Only the optional scAlu cohort competes with template loading here.
Borrow the 1/T encounter at 1 U RNP and 0.5/T dissociation from
l05_srp9. Return free dimer to the SRP assembly route. Account for
one 40S and one dimer in each inhibited equivalent, no RNA retained.
Use a 2/T ceiling on RNP departure shared with spontaneous release."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import proportional, share
from runs.contributions.l05_srp9 import pair, competing, occupied
from runs.contributions.translation import free


class DimerDelivery(Component):
    source = __doc__
    inactive: Stock = reads_amount(U)
    rnp: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(rnp, capacity=ceiling * rnp, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(
        rate=encounter * rnp * free,
        per_cycle=[spend(1, rnp), spend(1, free), form(1, inactive), form(1, rna)],
        publish_extent=True,
    )
    recover = cycle(
        rate=release * inactive,
        per_cycle=[spend(1, inactive), form(1, free), form(1, pair)], publish_extent=True,
    )


inactive = cell.stock(cytosol, "srp9_14_blocked_40s_capacity", U)
reaction = DimerDelivery(
    inactive=inactive,
    rnp=occupied,
    rna=competing,
    free=free,
    pair=pair,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    inactive: 0 * U,
}
