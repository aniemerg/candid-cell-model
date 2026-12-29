"""Q8N130 RHEA:71259. PMID 11880379 describes renal type IIc
transport in oocytes and developmental localization in rat kidney.
Use the supplied 79 µM apparent Pi Km as a proxy for active human
NaPi-IIc. With l08_napi2a's 1 mM per U, this gives 0.079 U.

Optional proximal tubule cohort. Both carriers draw from surface
phosphatase products. Type IIc imports two Na per divalent phosphate,
versus three through IIa. Their relative fluxes affect Na/K pump
work at a given phosphate recovery. Assume fixed permissive pH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l10_nak import sodium_in, sodium_out, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NeutralPhosphateEntry(Component):
    source = (
        "Borrow IIa 0.4/T turnover and 3 U Na midpoint. Use a lumped "
        "Na occupancy factor and an inward gradient. Assume a shared "
        "ceiling of two bath phosphate amounts per T."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    maximum = parameter(0.4 / T, nonnegative=True)
    km = parameter(0.079 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bath, capacity=ceiling * bath, grant=proportional)
    uptake = cycle(rate=maximum * carrier * bath / (bath + km) * no / (no + 3 * U),
                   per_cycle=[move(1, bath, inside), move(2, no, ni)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_napi2c", U)
route = NeutralPhosphateEntry(carrier=carrier, bath=phosphate, inside=phosphate_c,
                              no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Use a single surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow free NaPi-IIa 10 T mean residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
