"""OPM-O75385-Q9Y4P1, PMID 28821708. ULK1 directly phosphorylates
ATG4B Ser316 and inhibits LC3 processing. Use ULK1 within the
available initiation complex and primed Beclin sites as a proxy
for local contact. Reuse soluble PP2A-B55 capacity provisionally,
without assigning regulatory-subunit specificity to the study.
Compare LC3-PE recovery and precursor priming at fixed active ULK1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_phax import pp2a
from runs.contributions.l09_atg4b import enzyme
from runs.contributions.l09_ulk import kinase, primed, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Atg4Switch(Component):
    source = (
        "Assume inhibitory phosphorylation fully excludes ATG4B "
        "from both catalytic reactions until PP2A reset. At unit "
        "inputs use ULK1 priming scale with half opportunity at "
        "1 U primed sites. Assume reset 1/T at unit phosphatase. "
        "Only active pool retires during the short pulse."
    )
    kinase: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * active * atp * sites / (1 * U + sites),
                 per_cycle=[move(1, active, inhibited), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=hydrolysis * phosphatase * inhibited,
                  per_cycle=[move(1, inhibited, active), form(1, pi)])


inhibited = cell.stock(cytosol, "atg4b_ps316", U)
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("active_atg4b_access"),
    Atg4Switch(kinase=kinase, sites=primed, active=enzyme, inhibited=inhibited,
               phosphatase=pp2a, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U}
