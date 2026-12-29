"""Supply luminal UMP and compare MFNG extension or core-2 branching.

Each exchange moves two uridyl units in opposite directions. This cohort
is incremental to the unresolved background in l11_slc35a5. No assignment
of preexisting uptake to SLC35D4. Include ER demand for cytosolic donor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import donor
from runs.contributions.l11_slc35a5 import counter, lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DirectGolgiExchange(Component):
    source = (
        "R03 Q24JQ0 row 453821 IMP PMID 37890669, UniProt Q24JQ0 "
        "Golgi localization and UMP exchange. Select UDP-GlcNAc rather "
        "than assigning multiple substrates. Assume net influx at low "
        "occupancy, 1 U/T at unit inputs as for the aggregate A5 route. "
        "Share luminal UMP at twice this reference turnover. No selective "
        "channeling to NPC2 or direct A5 interaction assumed."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(counter, capacity=ceiling * counter, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=activity * carrier * outside * counter,
                     per_cycle=[move(1, outside, inside), move(1, counter, released)],
                     publish_extent=True)


active = cell.stock(cytosol, "golgi_slc35d4", U)
transport = DirectGolgiExchange(carrier=active, outside=donor, inside=lumen, counter=counter, released=ump)
supply = synthesis(active, 0 * U / T, source="Optional added cohort without sustained delivery.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T lifetime from l11_slc35a5.")
parts: tuple[Component, ...] = (transport, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
