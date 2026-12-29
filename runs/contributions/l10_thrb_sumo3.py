"""R-HSA-4719448. Optional pituitary-like TSHB negative response
element, separate from the positive l10_thrb pulse. At fixed T3-bound
THRB, increasing charged SUMO3 can recruit NCOR1 away from other
clients. Count one receptor and SUMO3 per marked or bound state and
one site per bound complex. UBC9 is discharged intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_arf import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias1 import pias1
from runs.contributions.l10_ppara import ncor
from runs.contributions.l10_sumo3 import charged
from runs.contributions.l10_thrb import ThrbTransfer
from runs.nuclear_inventory import cell, nucleus


class ThrbThreeTransfer(ThrbTransfer):
    source = (
        "R-HSA-4719448. Assume one PIAS1-dependent transfer to "
        "ligand-bound receptor before DNA capture. Borrow l10_thrb "
        "1/(U² T) scale. No editing during this pulse."
    )


class NegativeElement(Component):
    source = (
        "PMID 22930759 GH3 cell data implicate SUMO3 in T3-dependent "
        "TSHB occupancy and NCoR recruitment. Assume receptor marking "
        "mediates this effect with permissive SUMO1 background. Use "
        "1 T unit encounters and 2 T contacts as in l10_ppara."
    )
    receptor: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    repressed: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=encounter * receptor * vacant,
                 per_cycle=[spend(1, receptor), spend(1, vacant), form(1, occupied)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, receptor), form(1, vacant)])
    recruit = cycle(rate=encounter * occupied * scaffold,
                    per_cycle=[spend(1, occupied), spend(1, scaffold), form(1, repressed)],
                    publish_extent=True)
    reset = cycle(rate=release * repressed,
                  per_cycle=[spend(1, repressed), form(1, occupied), form(1, scaffold)])


waiting, marked, site, occupied, repressed = (
    cell.stock(nucleus, name, U) for name in (
        "tshb_t3_thrb", "tshb_ready_sumo3_thrb", "tshb_negative_tre",
        "tshb_tre_sumo3_thrb", "tshb_tre_sumo3_thrb_ncor1",
    )
)
parts: tuple[Component, ...] = (
    ThrbThreeTransfer(receptor=waiting, tagged=marked, ligase=pias1, donor=charged, discharged=free),
    NegativeElement(receptor=marked, vacant=site, occupied=occupied, scaffold=ncor, repressed=repressed),
    Access(pool=occupied).named("tshb_occupied_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (waiting, marked, site, occupied, repressed)}
