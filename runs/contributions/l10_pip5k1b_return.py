"""MAR06592. Compare SNX9 recruitment at fixed PIK3C2A flux with
and without alternative phosphorylation by DVL2-bound kinase. Surface
INPP5K can return the same headgroup, spending one ATP to ADP and
Pi per complete loop. No access to internalized PI(3,4)P2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_dvl2 import paired
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_inpp5k import pair


class SurfaceFiveReturn(Component):
    source = (
        "PMID 10777481 type I PIP kinases prefer PI4P but also accept "
        "PI(3,4)P2. Assume surface access by the shared beta complex "
        "and 10% of l06_dvl2 PI4P activity in the dilute limit. Relative "
        "efficiency and physiological contribution unresolved. Buffer H+."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * U * T), nonnegative=True)
    write = cycle(rate=transfer * kinase * substrate * atp,
                  per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


route = SurfaceFiveReturn(kinase=paired, substrate=pair, product=pip3, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
