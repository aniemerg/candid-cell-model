"""Kim et al., Nature 2006 doi:10.1038/nature04976. In neuronal
and biochemical studies CDK5 phosphorylation inhibits WAVE1-dependent
Arp2/3 activity. CDK5R1 is p35 in the existing active kinase.
At matched WRC and RAC3:GTP compare Arp recruitment with and without
kinase supply. Count both held and engaged in each protein balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dcx import kinase
from runs.contributions.l12_rac3 import active, wrc
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WaveInhibition(Component):
    source = (
        "Assume one inhibitory phosphate accessible before RAC docking. "
        "Borrow l01_dcx transfer at unit kinase and ATP and l12_rac3 "
        "docking kinetics unchanged. Take complete suppression of Arp "
        "recruitment as a limiting case. Assume effective phosphatase "
        "acts on undocked complexes with 4 T mean waiting time."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    reuse = share(marked, capacity=limit * marked, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    modify = cycle(rate=transfer * enzyme * free * atp,
                   per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    recover = cycle(rate=reset * marked, per_cycle=[move(1, marked, free), form(1, pi)])
    dock = cycle(rate=association * rac * marked,
                 per_cycle=[move(1, rac, held), spend(1, marked)])
    detach = cycle(rate=release * held, per_cycle=[move(1, held, rac), form(1, marked)])


marked = cell.stock(cytosol, "phospho_wave1_complex", U)
held = cell.stock(cytosol, "rac3_gtp_phospho_wave1_complex", U)
parts: tuple[Component, ...] = (
    WaveInhibition(enzyme=kinase, free=wrc, marked=marked, rac=active, held=held,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U, held: 0 * U}
