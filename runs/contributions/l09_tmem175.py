"""Q9BSA9 RHEA:34979. PMID 35750034 reports lysosomal proton
efflux at low luminal pH (below about 4.6). Isolate that regime
with an optional acid-competent channel pulse. K conductance
(PMID 37390818) is a separate mode, not an obligatory exchange.
Assume sustained outward driving force and buffered counterions.
The sialin allocation already limits combined proton withdrawal.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome, acid, displaced
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcidLeak(Component):
    source = (
        "Accessible acid is an amount, not a pH reading. Assume "
        "opening falls with reserve depletion, half at 1 U (half "
        "the ZnT initial reserve). Set initial leak to 0.2 U/T at "
        "1 U channel, one tenth of the total access ceiling."
    )
    channel: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    conductance = parameter(0.15 / (U * T), nonnegative=True)
    leak = cycle(rate=conductance * channel * lumen * lumen / (half + lumen),
                 per_cycle=[move(1, lumen, outside)], publish_extent=True)


channel = cell.stock(lysosome, "proton_competent_tmem175", U)
parts: tuple[Component, ...] = (
    AcidLeak(channel=channel, lumen=acid, outside=displaced),
    synthesis(channel, 0 * U / T, source="Optional acidic regime, no ongoing recruitment."),
    degradation(channel, 0.1 / T, source="Borrow ZnT active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {channel: 0 * U}
