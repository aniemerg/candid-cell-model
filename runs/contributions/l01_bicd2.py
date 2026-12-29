"""PMIDs 20386726 and 26051540. G2 nuclear envelope recruitment
in mammalian cells. Compare Rab6 cargo transport with and without
available pore contacts at equal cyclin B1:CDK1. Bound motor counts
one dynein, one dynactin and one BICD2 dimer. Model only docking
motifs on existing RanBP2, with SUMO and export activities independent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ireb2 import pair, atp_c, adp_c
from runs.contributions.l11_dynactin import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PoreMotorCapture(Component):
    source = (
        "Assume one limiting phosphate per accessible RanBP2 motif. "
        "Use 1 T effective transfer at unit kinase and ATP. Pool motor "
        "assembly before docking and borrow Rab6 capture at unit input. "
        "Assume 2 T residence and no dephosphorylation during G2 pulse. "
        "Nuclear displacement and movement costs remain unresolved."
    )
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=transfer * kinase * site * atp,
                  per_cycle=[move(1, site, primed), move(1, atp, adp)])
    dock = cycle(rate=binding * primed * motor,
                 per_cycle=[move(1, primed, retained), spend(1, motor)], publish_extent=True)
    leave = cycle(rate=off * retained, per_cycle=[move(1, retained, primed), form(1, motor)])


site = cell.stock(cytosol, "ranbp2_bicd2_sites", U)
primed = cell.stock(cytosol, "p_ranbp2_bicd2_sites", U)
retained = cell.stock(cytosol, "p_ranbp2_bicd2_dynactin_dynein", U)
parts: tuple[Component, ...] = (
    PoreMotorCapture(kinase=pair, atp=atp_c, adp=adp_c, site=site, primed=primed,
                     motor=active, retained=retained),
)
start: dict[Stock, Quantity] = {site: 0 * U, primed: 0 * U, retained: 0 * U}
