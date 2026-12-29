"""R-HSA-2169050. Select SMURF1 per PMID 11278251, extrapolating
from recombinant mouse Smad7 with human ligase and receptor. Assume
each blocked receptor unit represents a TGFB1:TGFBR2:phospho-TGFBR1
signaling complex with one accessible type I chain and one SMAD7.
Vary E2 charge and compare receptor return to SMAD2 versus RUNX2
tagging. Retain both modified clients together for subsequent sorting.
Each intermediate prior to final release holds one SMURF1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_smurf1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l12_tgfb1i1 import InhibitorBinding, blocked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmurfRecruitment(InhibitorBinding):
    source = "Borrow 1/(U T) binding and 0.5/T escape from SMAD7 occupancy."


class DualSmurfTransfer(Component):
    source = (
        "Two Ub per Reactome complex. Use shared UBE2D as a proxy, "
        "1/(U T) loading then 1/T transfer at each step. Assume "
        "SMAD7 first, then receptor and immediate ligase release. "
        "Count one Ub in first thioester and singly modified complex, "
        "two in second thioester and released pair."
    )
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    load = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    charge = cycle(rate=load * held * donor,
                   per_cycle=[move(1, held, first), move(1, donor, spent)])
    tag_smad = cycle(rate=transfer * first, per_cycle=[move(1, first, single)])
    reload = cycle(rate=load * single * donor,
                   per_cycle=[move(1, single, second), move(1, donor, spent)])
    tag_receptor = cycle(rate=transfer * second,
                         per_cycle=[move(1, second, dual), form(1, ligase)], publish_extent=True)


held, first, single, second, dual = states = tuple(cell.stock(cytosol, name, U) for name in (
    "smurf1_blocked_tgfbr1", "ub_smurf1_blocked_tgfbr1", "smurf1_ub_smad7_tgfbr1",
    "ub_smurf1_ub_smad7_tgfbr1", "ub_smad7_ub_tgfbr1",
))
parts: tuple[Component, ...] = (
    SmurfRecruitment(inhibitor=active, partner=blocked, bound=held),
    DualSmurfTransfer(held=held, donor=charged, spent=e2, first=first,
                      single=single, second=second, dual=dual, ligase=active),
    Access(pool=blocked).named("smad7_blocked_tgfbr1_access"),
    Access(pool=held).named("smurf1_blocked_tgfbr1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
