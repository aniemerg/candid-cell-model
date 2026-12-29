"""OPM-O75385-P51151. Saito et al. PMID 30511961 demonstrated
direct Ser179 transfer to human Rab9 and mark-dependent recruitment
of RIP1 in cardiac models. Borrow the latter for an optional cardiac
energy-stress pulse. Use a separate cytosol-facing membrane cohort,
excluding MPR carriers. Hepatocyte total copies do not constrain this
fraction. Keep the active ULK1 unit intact as an S555-ready proxy.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l09_ulk import kinase, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab9Scaffold(Component):
    source = (
        "Borrow Beclin priming rate of 1 U/T at unit inputs. "
        "Lump initial encounter into transfer. Assume capture at "
        "1/(U T) then 1 T residence with RIPK1. Track marked Rab9 "
        "after release with phosphate retained. No inference of "
        "fission or mitochondrial clearance from association alone."
    )
    ulk: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    rip: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * ulk * rab * atp,
                 per_cycle=[move(1, rab, pair), spend(1, ulk), move(1, atp, adp)])
    recruit = cycle(rate=capture * pair * rip,
                    per_cycle=[move(1, pair, scaffold), spend(1, rip)], publish_extent=True)
    exit_site = cycle(rate=release * scaffold,
                      per_cycle=[move(1, scaffold, marked), form(1, ulk), form(1, rip)])


rab = cell.stock(cytosol, "stress_membrane_rab9a", U)
pair = cell.stock(cytosol, "ulk1_rab9a_ps179", U)
rip = cell.stock(cytosol, "available_ripk1", U)
scaffold = cell.stock(cytosol, "ulk1_rab9a_ps179_ripk1", U)
marked = cell.stock(cytosol, "released_rab9a_ps179", U)
# Compare Beclin priming as Rab9 pulse varies. Include pair and scaffold
# in both ULK1 and Rab9 totals and scaffold in RIPK1. Only free RIPK1 turns over.
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    synthesis(rip, 0.1 * U / T, source="Assume replacement balancing 1 U free RIPK1."),
    degradation(rip, 0.1 / T, source="Borrow ULK relaxation scale for free adaptor."),
    Rab9Scaffold(ulk=kinase, rab=rab, atp=atp_c, adp=adp_c, pair=pair,
                 rip=rip, scaffold=scaffold, marked=marked),
    SharedDraw(pool=rip).named("cytosol_available_ripk1_shared_draw"),
)
start: dict[Stock, Quantity] = {rab: 0 * U, pair: 0 * U, rip: 1 * U, scaffold: 0 * U, marked: 0 * U}
