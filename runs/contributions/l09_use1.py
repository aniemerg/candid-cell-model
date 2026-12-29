"""Q9NZ43, ER p31 distinct from the ubiquitin E2 alias.
PMC2688544 identifies NAG/NBAS as a link between p31 and RINT1-ZW10.
Assume contact with the intact tether can precede Q completion.
Compare p24 docking at matched p31 with and without supplemental
BNIP1/STX18. Count seed once in both p31 and NRZ inventories, then
follow assembled p31 through the existing Q-set cycle.

PMID 35579278 row 9640 reports 107000 total copies per hepatocyte.
PMID 29449567 row 5262 reports 43.921 and 40.866 h half-lives.
Neither supplies an ER-free fraction or maps hours to T. Preserve
the short closed resident SNARE pulse of l11_bnip1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_bnip1 import bnip1, stx18, use1
from runs.contributions.l11_er_nsf import ready
from runs.contributions.l11_nrz import nrz
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class P31Recruitment(Component):
    source = (
        "Assume one p31 per NRZ, temporarily unavailable for docking. "
        "Completion restores the separately tracked Q and tether units "
        "for the same p24 docking event. Borrow ERPartnerChoice scales "
        "1/(U T) capture, 1/T release and 1/(U² T) completion."
    )
    qc: Stock = reads_amount(U)
    qb: Stock = reads_amount(U)
    qa: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    trio: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=on * tether * qc, per_cycle=[move(1, qc, bound), spend(1, tether)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, qc), form(1, tether)])
    complete = cycle(rate=recruitment * bound * qa * qb,
                     per_cycle=[move(1, bound, trio), spend(1, qa), spend(1, qb), form(1, tether)],
                     publish_extent=True)


seed = cell.stock(cytosol, "er_nrz_use1", U)
parts: tuple[Component, ...] = (
    P31Recruitment(qc=use1, qb=bnip1, qa=stx18, tether=nrz, bound=seed, trio=ready),
    *(Access(pool=s).named("use1_" + label + "_access") for s, label in (
        (use1, "p31"), (stx18, "qa"), (nrz, "nrz"), (seed, "seed"),
    )),
)
start: dict[Stock, Quantity] = {seed: 0 * U}
