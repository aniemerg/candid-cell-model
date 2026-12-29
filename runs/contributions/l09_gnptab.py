"""Q3T906. PMC4825028, mammalian hydrolase recognition assays.
Count active sites in processed Golgi alpha2-beta2-gamma2 complexes
with GNPTG availability implicit. Supply a high-mannose IDS pulse
as an alternative to premarked l09_nagpa input. Count both inputs
in delivery and retirement totals. No parallel mature IDS supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_nagpa import covered
from runs.contributions.l11_slc35a5 import lumen, counter
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GlcNAcPhosphotransfer(Component):
    source = (
        "EC 2.7.8.17. One GlcNAc-1-phosphate per accessible mannose "
        "and one UMP returned per UDP-GlcNAc, buffering protons. "
        "Select one site per client, lump cis-to-trans transit with "
        "marking and assume a shared Golgi donor pool. Match 1 T "
        "NAGPA service at unit enzyme and donor."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=efficiency * enzyme * donor * client,
                     per_cycle=[move(1, client, marked), move(1, donor, ump)], publish_extent=True)


active = cell.stock(cytosol, "golgi_gnptab_gnptg_sites", U)
precursor = cell.stock(cytosol, "golgi_high_mannose_ids", U)
parts: tuple[Component, ...] = (
    GlcNAcPhosphotransfer(enzyme=active, donor=lumen, client=precursor, marked=covered, ump=counter),
    synthesis(active, 0.1 * U / T, source="Assume unit steady supply as for NAGPA."),
    degradation(active, 0.1 / T, source="Borrow 10 T active NAGPA lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U}
