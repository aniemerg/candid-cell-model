"""Optional epithelial NaDC1 pulse at the same boundary as SGLT1.

Q13183 396111 (IDA). PMID 10894787 human NaDC1 expressed in Xenopus
oocytes under voltage clamp gave sodium Hill slope 2.3, consistent
with three sodium ions per divalent substrate. Follow transportable
divalent citrate only, buffering protonation on arrival. Track initial
inward demand, ignoring voltage changes, reversal and uncoupled leak.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_slc25a1 import citrate_c
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CitrateUptake(Component):
    source = (
        "Q13183. Approximate cooperative sodium dependence by an integer "
        "slope of two. Assume half response at the initial 3 U Na pool "
        "and 0.5/T initial fractional uptake at unit carrier, as for SLC25A29."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    received: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    _square = sodium * sodium
    enter = cycle(
        rate=rate * carrier * outside * _square / (_square + 9 * U * U),
        per_cycle=[spend(1, outside), spend(3, sodium), form(1, inside), form(3, received)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_slc13a2", U)
outside = cell.stock(cytosol, "divalent_citrate_outside", U)
transport = CitrateUptake(carrier=active, outside=outside, inside=citrate_c,
                          sodium=sodium_out, received=sodium_in)
supply = synthesis(active, 0.1 * U / T, source="Assume steady surface delivery.")
loss = degradation(active, 0.1 / T, source="Borrow illustrative 10 T sodium pump lifetime.")
parts: tuple[Component, ...] = (transport, supply, loss)
# No added citrate in the reference pulse. Vary outside with fixed Na stocks.
start: dict[Stock, Quantity] = {active: 1 * U, outside: 0 * U}
