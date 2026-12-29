"""An adhesion-responsive GRAF3 route to membrane RhoA reset.

A6NI28, PMID 24335996 supports RhoA GAP activity in smooth muscle.
PMC7226614 reports FAK/Src phosphorylation at GRAF3 Y376 and relief
of autoinhibition. Test only the MET-responsive adhesion cohort as
a conditional upstream input. Compare DIAPH1 growth at fixed GEF and
varied GRAF3. Hydrolysis leaves GDP on the same prenylated RhoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l12_met_pxn import enzyme, marked, reaction
from runs.contributions.l02_arhgap18 import signal, membrane, switch
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GrafSwitch(Component):
    source = (
        "Borrow paxillin relay kinetics and ARHGAP18 catalytic scale "
        "in the dilute regime. Assume complete autoinhibition, one "
        "effective phosphate, 4 T implicit phosphatase reset and 2/T "
        "availability for competing loss and activation."
    )
    relay: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(closed, capacity=limit * closed, grant=proportional)
    erase = parameter(0.25 / T, nonnegative=True)
    activate = cycle(rate=reaction.activity * relay * met * atp * closed / (reaction.half + met),
                     per_cycle=[move(1, closed, active), move(1, atp, adp)])
    silence = cycle(rate=erase * active, per_cycle=[move(1, active, closed), form(1, pi)])
    hydrolyze = cycle(rate=switch.catalytic * active * on,
                      per_cycle=[move(1, on, off), form(1, pi)], publish_extent=True)


closed = cell.stock(cytosol, "closed_arhgap42", U)
active = cell.stock(cytosol, "arhgap42_py376", U)
parts: tuple[Component, ...] = (
    GrafSwitch(relay=enzyme, met=marked, closed=closed, active=active, on=signal,
               off=membrane, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(closed, 0 * U / T, source="Supply optional smooth muscle cohort."),
    degradation(closed, 0.1 / T, source="Borrow 10 T GAP lifetime after reset."),
)
start: dict[Stock, Quantity] = {closed: 0 * U, active: 0 * U}
