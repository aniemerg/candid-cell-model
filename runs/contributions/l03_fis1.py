"""Q9Y3D6, PMID 30842096. Human FIS1 associates with MFN2
and inhibits GTPase activity. Model the inhibited fraction as
a paused trans pair at apposed outer membranes. This state choice
and exclusion of TBC1D15 are hypotheses. No direct scission step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mfn2 import paired
from runs.contributions.l11_tbc1d15 import site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MitofusinPause(Component):
    source = (
        "Reserve one FIS1 per pair. Borrow the TBC1D15 capture "
        "and release constants to compare partners on equal terms. "
        "Assume negligible hydrolysis while occupied."
    )
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * receptor * docked,
                 per_cycle=[move(1, docked, paused), spend(1, receptor)], publish_extent=True)
    release = cycle(rate=off * paused,
                    per_cycle=[move(1, paused, docked), form(1, receptor)])


paused = cell.stock(cytosol, "fis1_mfn2_pair_two_gtp", U)
# PMID 29449567 Data 2 row 1655. Use nondividing hepatocyte total
# protein as a proxy for free sites only, at local 10 min/T.
loss = 0.693147 / (((84.927 + 101.135) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    MitofusinPause(receptor=site, docked=paired, paused=paused),
    Access(pool=paired).named("mfn2_pair_access"),
    Access(pool=site).named("fis1_site_access"),
    degradation(site, loss, source="Free FIS1 pulse supplied via ATP13A1 retargeting."),
)
# At fixed site supply compare TBC1D15 recruitment and RAB7A
# hydrolysis as MFN2 pairs accumulate. Count two MFN2 and two
# GTP per paused unit, plus one FIS1 outside the GAP-bound pool.
start: dict[Stock, Quantity] = {paused: 0 * U}
