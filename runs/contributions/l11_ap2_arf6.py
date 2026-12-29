"""Compare clathrin seed formation and p24 return with varying AP2.

Count the recruited site in AP2 and ARF6-GTP totals and the second
complex also in ARFGAP1. Handoff releases GDP-bound ARF6 and one Pi
per AP2 delivered to the PIP2-bound pool. Clathrin recruitment then
uses the existing two-adaptor route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arap2 import active, mobile
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ap2_seed import attached
from runs.contributions.l11_gapvd1 import free
from runs.contributions.l11_p24 import gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArfAdaptorBinding(Component):
    source = (
        "R-HSA-8856808 PMID 15802264 ARF6-GTP recruits AP2 without "
        "phosphoinositides in vitro. PMID 21499258 ARFGAP1 coat and "
        "GAP activity in AP2 trafficking. Assume one tetramer, either "
        "alpha isoform, per ARF and rapid exchange of Golgi-accessible "
        "GAP with cytosol. Couple productive hydrolysis to PIP2 capture "
        "as an ordering hypothesis. Protect bound GAP. Borrow EPN3 "
        "unit encounter, 2 T residence and two pools/T access. Use "
        "ARAP2 1/T reset at unit lipid, buffered water. Preserve "
        "existing abundance since hepatocyte counts lack assembly state."
    )
    arf: Stock = reads_amount(U)
    ap2: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gap, capacity=ceiling * gap, grant=proportional)
    sites = share(site, capacity=ceiling * site, grant=proportional)
    exits = share(held, capacity=ceiling * held, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * arf * ap2, per_cycle=[move(1, ap2, site), spend(1, arf)])
    release = cycle(rate=escape * site, per_cycle=[move(1, site, ap2), form(1, arf)])
    bind = cycle(rate=capture * site * gap, per_cycle=[move(1, site, held), spend(1, gap)])
    leave = cycle(rate=escape * held, per_cycle=[move(1, held, site), form(1, gap)])
    reset = cycle(rate=hydrolysis * held * lipid,
                  per_cycle=[move(1, held, attached), spend(1, lipid), form(1, gap),
                             form(1, resting), form(1, pi)], publish_extent=True)


site = cell.stock(cytosol, "arf6_gtp_ap2", U)
held = cell.stock(cytosol, "arf6_gtp_ap2_arfgap1", U)
parts: tuple[Component, ...] = (
    ArfAdaptorBinding(arf=active, ap2=free, site=site, gap=gap, held=held, lipid=pip2,
                      attached=attached, resting=mobile, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
