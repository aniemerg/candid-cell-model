"""P35568 R-HSA-74736. Compare HRAS exchange and PIP3 at fixed
INSR and varied soluble GRB2:SOS1. Select the co-occupied branch.
Count a single IRS1 and one class IA PI3K in each docked complex.
The additional phosphate, paid separately from Y612, leaves on
SOS1 handoff. Count one SOS1 across soluble, docked and GEF states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_tns2 as ref
from runs.contributions.l07_egfr_mek2 import soluble, gef
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DualDocking(Component):
    source = (
        "PMC413414 supports simultaneous GRB2 and PI3K occupancy "
        "at distinct IRS1 sites after insulin stimulation. Use one "
        "additional INSR mark with rapid GRB2:SOS1 capture. Borrow "
        "1/T unit-input marking and EGFR relay 1 T phosphatase "
        "reset. Assume PI3K activity persists with p85 retained "
        "during this encounter and SOS1 joins the shared HRAS GEF."
    )
    kinase: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * kinase * complexed * soluble * atp,
                    per_cycle=[move(1, complexed, dual), spend(1, soluble), move(1, atp, adp)])
    release = cycle(rate=reset * dual, per_cycle=[
        move(1, dual, complexed), form(1, delivered), form(1, pi),
    ], publish_extent=True)
    signal = cycle(rate=ref.path.conversion * dual * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


dual = cell.stock(cytosol, "irs1_pi3k_grb2_sos1", U)
parts: tuple[Component, ...] = (
    DualDocking(kinase=ref.receptor, complexed=ref.bound, soluble=soluble, dual=dual,
                delivered=gef, lipid=ref.pip2, product=ref.pip3, atp=ref.atp_c,
                adp=ref.adp_c, pi=ref.phosphate_c),
    Access(pool=ref.bound).named("irs1_pi3k_access"),
    Access(pool=soluble).named("recruitable_grb2_sos1_access"),
)
start: dict[Stock, Quantity] = {dual: 0 * U}
