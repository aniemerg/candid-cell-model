"""Q9Y3Q4 RHEA:29463. PMID 20713547, mouse sinoatrial and
heterologous measurements support PKA modulation in addition
to direct cAMP activation. Extrapolate both routes to human HCN4.
Compare PKIG at matched cAMP during imposed hyperpolarization.
Monitor pump demand without inferring heart rate.

Each state holds one assembled tetramer, with one effective
phosphate retained in either marked state until the pulse ends.
Use HCN1 separate Na and K balances, fixed inward voltage bias
and no channel turnover. Cyclic nucleotide binding is nondepleting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l08_hcn1 import HcnOne
from runs.contributions.l08_hcn2 import MixedHcn
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HcnMark(Component):
    source = (
        "Assume only closed channels are kinase-accessible, with one "
        "T transfer time at unit ATP and active PKA alpha. Buffer Mg "
        "and protons. No reset in this short interval."
    )
    kinase: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * closed * kinase * atp,
                 per_cycle=[move(1, closed, modified), move(1, atp, adp)], publish_extent=True)


closed, opened, marked, marked_open = (
    cell.stock(cytosol, "hcn4_" + stage, U) for stage in ("closed", "open", "p_closed", "p_open")
)
# Borrow mixed HCN 0.19 U cAMP midpoint as a proxy. Represent
# phosphorylation by slower closing at the same opening drive.


class PhosphoGate(MixedHcn):
    source = "Assume twofold longer open residence after the positive activation shift."
    shut = flow(source=HcnOne.opened, target=HcnOne.closed, rate=0.5 * HcnOne.closing * HcnOne.opened)


parts: tuple[Component, ...] = (
    HcnMark(kinase=pka, closed=closed, modified=marked, atp=atp_c, adp=adp_c),
    Access(pool=closed).named("hcn4_access"),
    MixedHcn(closed=closed, opened=opened, signal=camp, ni=sodium_in,
             no=sodium_out, ki=potassium_in, ko=potassium_out).named("hcn4_unmarked"),
    PhosphoGate(closed=marked, opened=marked_open, signal=camp, ni=sodium_in,
                no=sodium_out, ki=potassium_in, ko=potassium_out),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (closed, opened, marked, marked_open)}
