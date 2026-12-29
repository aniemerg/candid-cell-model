"""R-HSA-5694288 and R-HSA-5694435/6, PMIDs 21525241, 19269366 and 25619253.

Resolve cTAGE5 recruitment on occupied long TANGO1, with both retained
at ER exit. PMID 25202031 supports cTAGE5 concentration of SEC12.
Hold one PREB (SEC12) per staged complex at the ER membrane.
Return it with cTAGE5 and TANGO1. Assume it can still activate
SAR1A at the free GEF rate for subsequent cargo. No extra GTP
charge for SAR1A-GTP already recruited from the common pool. Select
the SEC23A/24C branch only here. Existing basal routes remain pooled.
Compare SERT export at fixed positive SAR1A, SEC23A, SEC24C, TANGO1
and COL7A1 with and without cTAGE5 supply. Count ready, staged and
coated in both adaptor and SAR1A totals. Staged and coated each carry
one VII protomer and one generic coat slot, only staged still holds
HSP47, TANGO1 and cTAGE5. One phosphate released per uncoating.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l01_mia3 import occupied, site
from runs.contributions.l02_col7_export import outbound
from runs.contributions.l02_hsp47 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_copii import free
from runs.contributions.l11_sar1a import active as sar, resting
from runs.contributions.l11_sar1b import gef
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_sec24c import adaptor
from runs.contributions.l11_ulk_sec23a import free as sec23
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualReceptorExit(Component):
    source = (
        "Assume one cTAGE5 site per TANGO1 site. Commit one inner "
        "coat set at l11_sec24c unit-partner capture rate. Transfer "
        "l01_mia3 handoff rate at unit partners. Assign exit-site "
        "release the same delay as uncoating. Free cTAGE5 has assumed "
        "100 T mean lifetime and matching supply at 1 U."
    )
    sec12: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    staged: Stock = reads_amount(U)
    tango: Stock = reads_amount(U)
    hsp: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transit: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assemble = parameter(0.9 / (U * U * T), nonnegative=True)
    recruit = parameter(1.8 / (U * U * U * U * T), nonnegative=True)
    release = parameter(1.6 / T, nonnegative=True)
    hydrolysis = parameter(1.6 / T, nonnegative=True)
    abort = parameter(0.5 / T, nonnegative=True)
    # Reversible assembly prevents a cargo-free sink for shared adaptors.
    bind = cycle(rate=assemble * switch * adapter * subunit,
                 per_cycle=[move(1, switch, ready), spend(1, adapter), spend(1, subunit)])
    recycle = cycle(rate=abort * ready,
                    per_cycle=[move(1, ready, switch), form(1, adapter), form(1, subunit)])
    activation = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=activation * staged * inactive * gtp,
                     per_cycle=[move(1, inactive, switch), move(1, gtp, gdp)], publish_extent=True)
    stage = cycle(rate=recruit * ready * receptor * cargo * coat * sec12,
                  per_cycle=[spend(1, ready), spend(1, sec12), spend(1, receptor), spend(1, coat), move(1, cargo, staged)])
    exit_site = cycle(rate=release * staged,
                      per_cycle=[move(1, staged, carrier), form(1, receptor),
                                 form(1, tango), form(1, hsp), form(1, sec12)], publish_extent=True)
    uncoat = cycle(rate=hydrolysis * carrier,
                   per_cycle=[move(1, carrier, transit), form(1, inactive), form(1, pi),
                              form(1, coat), form(1, adapter), form(1, subunit)], publish_extent=True)


ctage = cell.stock(cytosol, "er_ctage5_site", U)
staged = cell.stock(cytosol, "er_ctage5_tango1_hsp47_col7_coat", U)
ready = cell.stock(cytosol, "er_sar1a_sec23a_sec24c", U)
coated = cell.stock(cytosol, "copii_col7_sar1a_sec23a_sec24c", U)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    DualReceptorExit(sec12=gef, gtp=gtp, gdp=gdp, receptor=ctage, cargo=occupied, coat=free, staged=staged,
                     tango=site, hsp=active, carrier=coated, subunit=sec23,
                     adapter=adaptor, switch=sar, inactive=resting, ready=ready,
                     transit=outbound, pi=phosphate_c),
    Access(pool=ready).named("col7_coat_commitment"),
    Access(pool=sec23).named("sec23a_tango_or_edge"),
    synthesis(ctage, 0.01 * U / T, source=DualReceptorExit.source),
    degradation(ctage, 0.01 / T, source=DualReceptorExit.source),
    SharedDraw(pool=ctage).named("cytosol_er_ctage5_site_shared_draw"),
)
start: dict[Stock, Quantity] = {ctage: 1 * U, staged: 0 * U, ready: 0 * U, coated: 0 * U}
