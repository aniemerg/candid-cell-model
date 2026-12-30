"""R-HSA-4655355. Follow one SUMO2 per passenger subunit.

PMID 18946085 supports the Borealin RANBP2/SENP3 cycle. PMID 22464730
identifies the RanGAP1-SUMO1 and UBC9 partners. PMC9913629 finds human
Aurora B SUMOylation at early mitotic centromeres depends on RANBP2.
Retain the Reactome PIAS3 assignment for K202, requiring RANBP2 access
for both steps. Assume rapid assembly proportional to available partner
occupancy at low enzyme engagement, without sequestering a stable E3.
After envelope breakdown the nuclear pools are accessible to the CPC.

Follow just the doubly modified route with Borealin first as a bookkeeping
choice. Interpret each l09_klhl13 chromosomal Aurora B as one intact CPC.
Only fully reset complexes rejoin the pool for later KLHL13 relocation.
This approximates phase order, without inferring direct ubiquitin exclusion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_hnrnpc import ranbp2
from runs.contributions.l09_arf import free
from runs.contributions.l09_klhl13 import chromosomal
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aurka_sumo import active as protease
from runs.contributions.l10_nr5a1 import pias3
from runs.contributions.l10_sumo2 import charged, mature
from runs.contributions.l10_ubc9_k14 import tag_gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PassengerMarks(Component):
    source = (
        "Assume 0.5 U half occupancy for each E3 partner, matching total "
        "UBC9 at baseline. Borrow unit-input RANBP2 transfer and 2 T "
        "removal at 1 U protease. AURKB editing enzyme unresolved."
    )
    ran: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    ubc9: Stock = reads_amount(U)
    pias: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    cpc: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    senp: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    editing = parameter(0.5 / (U * T), nonnegative=True)
    _complex = ran * (gap / (gap + 0.5 * U)) * (ubc9 / (ubc9 + 0.5 * U))
    borealin = cycle(
        rate=transfer * _complex * cpc * donor,
        per_cycle=[move(1, cpc, single), move(1, donor, ubc9)],
    )
    aurora = cycle(
        rate=transfer * pias * single * donor * (_complex / (_complex + 0.5 * U)),
        per_cycle=[move(1, single, double), move(1, donor, ubc9)],
        publish_extent=True,
    )
    clear_aurora = cycle(
        rate=editing * double * editor,
        per_cycle=[move(1, double, single), form(1, sumo)],
    )
    clear_borealin = cycle(
        rate=editing * single * senp,
        per_cycle=[move(1, single, cpc), form(1, sumo)],
    )


senp3 = cell.stock(cytosol, "mitotic_senp3", U)
single = cell.stock(cytosol, "cpc_sumo2_cdca8", U)
double = cell.stock(cytosol, "cpc_sumo2_cdca8_sumo2_aurkb", U)
marks = PassengerMarks(
    ran=ranbp2, gap=tag_gap, ubc9=free, pias=pias3, donor=charged, sumo=mature,
    cpc=chromosomal, single=single, double=double, senp=senp3, editor=protease,
)
parts: tuple[Component, ...] = (
    marks, Access(pool=chromosomal).named("chromosome_aurkb_access"),
    Access(pool=single).named("cdca8_sumo2_access"),
    Access(pool=charged).named("sumo2_ubc9_access"),
    synthesis(senp3, 0.05 * U / T, source="Assume delivery at 0.5 U as for SENP1."),
    degradation(senp3, 0.1 / T, source="Borrow SENP1 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {senp3: 0.5 * U, single: 0 * U, double: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_senp3 = measured_lifetime("SENP3", senp3)
parts = life_senp3.renew(parts)
start.update(life_senp3.start)
