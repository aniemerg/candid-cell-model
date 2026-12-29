"""CPX-848, PMID 36599985 human METTL1-WDR4 tRNA complex.

Use the existing nuclear Phe G46 substrate, XPOT export and TRMT5
handoff. Each assembled pair retains one catalytic and one recognition
subunit. The donor in the complex description is transient. Only
l05_mettl1.mark consumes SAM and forms SAH, once per substrate.
AKT1 and RSK can still transfer assembled pairs to the inactive state.

Reassign a fraction of l05_mettl1.active to unassembled chains. For an
assembly-only pulse suppress the preassembled input l05_mettl1.supply.
Existing free-complex loss removes both chains. Include the inactive
phosphorylated stock in both totals. No activity of isolated METTL1
assumed in this Phe cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_mettl1 import active
from runs.nuclear_inventory import cell, nucleus


class WriterAssembly(Component):
    source = (
        "Assume stable 1:1 association on the short free-chain pulse, "
        "with one T mean encounter at unit partners to match Phe "
        "methylation at 4 U SAM. Free chains supplied after import."
    )
    writer: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * writer * reader,
                     per_cycle=[move(1, writer, pair), spend(1, reader)], publish_extent=True)


writer = cell.stock(nucleus, "unassembled_mettl1", U)
reader = cell.stock(nucleus, "unassembled_wdr4", U)
parts: tuple[Component, ...] = (WriterAssembly(writer=writer, reader=reader, pair=active).named("wdr4_writerassembly"),)
start: dict[Stock, Quantity] = {writer: 0 * U, reader: 0 * U}
