"""R-HSA-1482647. PNPLA2 moves the acyl chain of a monoacylglycerol onto DAG.

With the optional droplet cohort of l05_pnpla2 and l01_lipe compare
free glycerol, the DAG and monoacylglycerol left for LIPE, and oleate
release as PNPLA2 varies. The transfer needs no ATP or CoA. One
1-oleoylglycerol gives its chain to the free sn-2 position of the
1-oleoyl-3-palmitoyl DAG and leaves as glycerol, which GK and AQP3 use.
The triacylglycerol made here carries oleate at sn-2, so it is kept
apart from the sn-2 palmitoyl cohort. PNPLA2 hydrolyzes it back to the
same DAG and free oleate. Over one pass a monoacylglycerol is split
into glycerol and oleate with the chain parked in the droplet between.
ABHD5 and G0S2 act through the same active PNPLA2 stock. PNPLA2 is
retained. Each chain and each glycerol backbone is counted once.
Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_lipe import glycerol, oleate
from runs.contributions.l05_ephx2 import mono
from runs.contributions.l05_pnpla2 import dag, lipase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AcylglycerolTransacylation(Component):
    source = (
        "Reactome R-HSA-1482647 with Q96AD5. Jenkins et al. 2004 J "
        "Biol Chem 279:48968 (PMID 15364929), purified human enzymes "
        "from Sf9 cells: iPLA2zeta (PNPLA2), with iPLA2epsilon and "
        "iPLA2eta, has triacylglycerol lipase activity and an "
        "acylglycerol transacylase activity that uses mono-olein as "
        "acyl donor and makes triolein from a diolein acceptor. No "
        "rate constant is taken from the paper. "
        "Borrowed: the l05_pnpla2 0.5/(U T) hydrolysis and its sn-2 "
        "position for the product. "
        "Assumed: transfer at 0.1/(U² T), a fifth of hydrolysis at "
        "unit monoacylglycerol, to the free sn-2 hydroxyl of 1,3-DAG. "
        "Rapid access of the ER monoacylglycerol to the droplet as in "
        "l01_lipe. PNPLA3 is not in the cell and is left out. The mono to "
        "mono transfer of R-HSA-1482654 is in l10_pnpla2_2mag_to_dag, on "
        "the 2-MAG pool rather than this 1-oleoylglycerol."
    )
    lipase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    transacylate = cycle(
        rate=transfer * lipase * donor * acceptor,
        per_cycle=[spend(1, donor), move(1, acceptor, product), form(1, backbone)],
        publish_extent=True,
    )
    release = cycle(
        rate=hydrolysis * lipase * product,
        per_cycle=[move(1, product, acceptor), form(1, chain)], publish_extent=True,
    )


tag = cell.stock(cytosol, "droplet_12_dioleoyl_3_palmitoyl_tag", U)
# Policies for the DAG and the monoacylglycerol are with their owners,
# l05_pnpla2 and l05_ephx2, where LIPE also draws on both.
parts: tuple[Component, ...] = (
    AcylglycerolTransacylation(lipase=lipase, donor=mono, acceptor=dag, product=tag,
                               backbone=glycerol, chain=oleate).named("l10_pnpla2_mag_dag_transacylase"),
)
start: dict[Stock, Quantity] = {tag: 0 * U}
