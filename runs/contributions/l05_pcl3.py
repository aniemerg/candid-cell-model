"""An off-chromatin EZH1 pool formed by exchanging PCL partners.

R03 CPX-2323 roster (ECO:0005547, inferred) differs from CPX-2320 by
Q5T6S3 in place of Q9Y483. CPX-2329 already uses Q5T6S3. The existing
bound1 contains both RBBP7 and EPOP within its common set, so neither
is added again. Retain the original one-set accounting despite unresolved
(0) multiplicities. Direct exchange is a lumped route through intermediates.

doi:10.1038/s41467-025-68280-5, biochemical and mouse epiblast-like cell
work, supports restricted chromatin targeting by EPOP. Model only an
optional untargeted fraction during partner exchange. Its residence time
is a hypothesis. No relative catalytic defect is assigned to the PCL3
variant. Its possible chromatin-bound population is outside this pulse.
The existing writers remain the only consumers of H3K27 substrate.

Increase exchange from the reference with identical EZH1 and PCL3 pools.
Count the held state once each toward EZH1, the common set and PCL3.
Follow both writers because this route also competes for the EZH2 partner.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.nuclear_inventory import bound1, cell, free1, nucleus, shared, specific1, specific2


class PclExchange(Component):
    source = (
        "CPX-2323 Description and Identifiers. Assume exchange plus final "
        "disassembly, retaining EZH1 and common partners until release. "
        "Borrow 0.5/T disassembly and proportional 2/T allocation from "
        "the shared PRC2 comparison. No added exchange in the reference."
    )
    original: Stock = reads_amount(U)
    ezh1: Stock = reads_amount(U)
    common: Stock = reads_amount(U)
    old_partner: Stock = reads_amount(U)
    pcl3: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    exchange = parameter(0 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    original_access = share(original, capacity=ceiling * original, grant=proportional)
    partner_access = share(pcl3, capacity=ceiling * pcl3, grant=proportional)
    swap = cycle(
        rate=exchange * original * pcl3,
        per_cycle=[spend(1, original), spend(1, pcl3), form(1, retained), form(1, old_partner)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * retained,
        per_cycle=[spend(1, retained), form(1, ezh1), form(1, common), form(1, pcl3)],
        publish_extent=True,
    )


held = cell.stock(nucleus, "untargeted_ezh1_pcl3_epop", U)
partition = PclExchange(
    original=bound1, ezh1=free1, common=shared, old_partner=specific1, pcl3=specific2, retained=held,
)
parts: tuple[Component, ...] = (partition,)
start: dict[Stock, Quantity] = {held: 0 * U}
