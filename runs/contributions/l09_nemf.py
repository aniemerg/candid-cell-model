"""One final alanine transfer on a NEMF-bound 60S client.

R-HSA-9948458, PMIDs 33909987 and 33406423 support mammalian alanine
tailing. Resolve one transfer from a charged tRNA. Select an optional
pre-existing peptidyl-tRNA-Ala cohort with an incomplete tail so the
deacylated departing tRNA can reenter AARS1. The incoming tRNA stays
on the peptide until ANKZF1 cleavage. No assumption that all stalled
chains require this step. The direct l09_ltn1 input remains available.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_aars1 import charged, free
from runs.contributions.l06_rqc import available
from runs.contributions.l09_ltn1 import stages
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlanineTailing(Component):
    source = (
        "One RQC slot reserves NEMF with downstream LTN1 and TCF25. "
        "Expose the reserved pair for docking after extension. "
        "Retain the slot through tagging and extraction, using l06_rqc "
        "binding and l06_aars1 elongation scales. No further ATP charge "
        "after AARS1 loading. Accessory factors assumed abundant."
    )
    chain: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    reservation: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    binding = parameter(3 / (U * T), nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * chain * slot,
                 per_cycle=[spend(1, chain), spend(1, slot), form(1, active)])
    extend = cycle(rate=activity * active * incoming,
                   per_cycle=[move(1, active, extended), move(1, incoming, released), form(1, reservation)],
                   publish_extent=True)


class TailRecruitment(Component):
    source = (
        "R-HSA-9948318, PMIDs 25578875 and 40169231. Count one "
        "LTN1 and TCF25 recruitment set per waiting NEMF:60S. "
        "Release that reservation into a common docking pool upon "
        "tail completion. Borrow l06_rqc 3/(U T) encounter scale. "
        "The 0.1 U RQC supply is synthetic. Total hepatocyte LTN1 "
        "and RPL10 copies do not establish active slot numbers."
    )
    waiting: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(3 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * waiting * pair,
                    per_cycle=[spend(1, pair), move(1, waiting, assembled)],
                    publish_extent=True)


waiting = cell.stock(cytosol, "nemf_60s_completed_alanine_tail", U)
pair = cell.stock(cytosol, "rqc_reserved_ltn1_tcf25", U)
chain = cell.stock(cytosol, "rqc_60s_incomplete_alanine_tail", U)
active = cell.stock(cytosol, "nemf_60s_incomplete_alanine_tail", U)
route = AlanineTailing(chain=chain, slot=available, active=active,
                       incoming=charged, released=free, extended=waiting, reservation=pair)
recruitment = TailRecruitment(waiting=waiting, pair=pair, assembled=stages[0])
parts: tuple[Component, ...] = (route, recruitment, Access(pool=charged).named("alanyl_trna_access"))
# Count waiting in ribosome, tRNA and NEMF totals. Count pair in
# LTN1 and TCF25 totals instead of waiting. Active still holds all three. Compare ordinary alanine elongation as this input rises.
start: dict[Stock, Quantity] = {waiting: 0 * U, pair: 0 * U, chain: 0 * U, active: 0 * U}
