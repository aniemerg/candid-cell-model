"""Q8WUX1, RHEA:71135. Human SN2 expressed in mammalian cells
(PMID 11243884). The reported histidine Km of 0.6 mM at pH 8.0
does not set a midpoint in U. Treat only neutral histidine here.
Assume competing System N substrates negligible for this pulse.

Track histidine with HARS1, HDC and CARNS1. One sodium enters
per histidine while a proton leaves. The finite bath can support
reversal as substrate and ion amounts change.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_carns1 import his
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HistidineTransport(Component):
    source = (
        "Assume symmetric dilute flux with equal effective volumes. "
        "Use NHE1's synthetic sodium and proton scales of 3 U and 1 U. "
        "Choose 0.3/T per unit carrier and histidine at reference ions."
    )
    transporter: Stock = reads_amount(U)
    intracellular: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    exchange = parameter(0.1 / (U * U * U * T), nonnegative=True)
    uptake = cycle(rate=exchange * transporter * bath * no * hi,
                   per_cycle=[move(1, bath, intracellular), move(1, no, ni), move(1, hi, ho)],
                   publish_extent=True)
    reverse = cycle(rate=exchange * transporter * intracellular * ni * ho,
                    per_cycle=[move(1, intracellular, bath), move(1, ni, no), move(1, ho, hi)],
                    publish_extent=True)


active = cell.stock(cytosol, "surface_snat5", U)
bath = cell.stock(cytosol, "outside_histidine", U)
route = HistidineTransport(transporter=active, intracellular=his, bath=bath, ni=sodium_in,
                          no=sodium_out, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Pulse preexisting transporters only."),
    degradation(active, 0.1 / T, source="Borrow NHE1 illustrative 10 T membrane lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bath: 0 * U}
