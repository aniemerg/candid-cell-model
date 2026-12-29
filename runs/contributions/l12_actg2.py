"""P63267 RHEA:13065. Optional visceral muscle pulse. Interpret
l02_mypt1 regulatory sites as individual head equivalents outside
l03_mylk's buffered-actin motor cohort. Borrow attached-state
dephosphorylation and slow latch detachment from Hai and Murphy,
doi:10.1152/ajpcell.1988.255.1.C86. No force or velocity calibration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_mypt1 import active, modified, plain
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VisceralAssembly(Component):
    source = (
        "Start with ATP-loaded ACTG2. Lump incorporation and hydrolysis "
        "at 0.6/T as for ACTB growth. Assume one accessible head contact "
        "per tracked subunit. Unit-input capture, productive cycling and "
        "MYPT1 reset hazards of 1/T. Assume tenfold slower latch release "
        "than cycling at unit ATP. Ignore rephosphorylation while attached."
    )
    monomer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    latch: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    heads = share(head, capacity=limit * head, grant=proportional)
    contacts = share(attached, capacity=limit * attached, grant=proportional)
    addition = parameter(0.6 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(1 / (U * T), nonnegative=True)
    slow = parameter(0.1 / T, nonnegative=True)
    grow = cycle(rate=addition * monomer, per_cycle=[move(1, monomer, site), form(1, pi)])
    bind = cycle(rate=capture * site * head, per_cycle=[move(1, site, attached), spend(1, head)])
    detach = cycle(rate=turnover * attached * atp,
                   per_cycle=[move(1, attached, site), form(1, head), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    hold = cycle(rate=reset * phosphatase * attached,
                 per_cycle=[move(1, attached, latch), form(1, pi)], publish_extent=True)
    leave = cycle(rate=slow * latch, per_cycle=[move(1, latch, site), form(1, resting)])


monomer, site, attached, latch = (
    cell.stock(cytosol, name, U) for name in (
        "actg2_atp", "actg2_filament_adp", "actg2_phospho_head", "actg2_latch",
    )
)
reaction = VisceralAssembly(monomer=monomer, site=site, head=modified, resting=plain,
                            attached=attached, latch=latch, phosphatase=active,
                            atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
# Both contacts retain one head and one ADP-actin. Only attached retains head phosphate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (monomer, site, attached, latch)}
