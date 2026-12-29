"""Lamin-anchored SUN2 and free nesprin-1 make the envelope sites that dock kinesin-1.

UPB-Q8NF91-Q9UH99 (UniProtKB 2026_04, Q8NF91 SUBUNIT, record PMIDs
28716842, 12163176 and 18396275). The nesprin entries state that SUN
and KASH proteins seem to bind each other promiscuously. That
sentence and its PMID 18396275 citation were read on the SYNE3 entry
(Q6ZMZ3) in this pass, not on Q8NF91 itself, and the three papers
were not opened. The contact is KASH tail to SUN domain in the lumen, so
SYNE1 on the outer membrane and SUN2 on the inner membrane are joined
across the perinuclear space and not merely members of one complex.

l12_syne1 supplies nesprin-1 sites already on SUN. Resolve that
assembly the way l01_sun2 did for nesprin-2G. A lamin A anchored SUN2
set captures one free nesprin-1 set and becomes an l12_syne1 site,
which can then dock kinesin-1. Either supply can limit: without free
nesprin-1 no site forms, and anchored SUN2 is the pool that nesprin-2G
cable sites also use, so nesprin-1 and nesprin-2G compete for SUN2 and
kinesin docking trades against FHOD1 actin cables. A site releases
its SUN2 only while no motor is docked.

Sites supplied directly to l12_syne1 now count one anchored SUN2 set
and one nesprin-1 set each and can uncouple. Hepatocyte half-lives
(SYNE1 32.703 and 29.393 h, SUN2 35.91 and 34.751 h, PMID 29449567
Data 2 rows 4720 and 4701) are not dissociation times and add no loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sun2 import anchored
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_syne1 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KashCoupling(Component):
    source = (
        "UniProt Q8NF91 and PMID 18396275, qualitative. Matched "
        "functional sets, no subunit counts inferred, as in l01_sun2. "
        "Borrow its 0.6/(U T) capture and 0.2/T release so nesprin-1 "
        "and nesprin-2G meet anchored SUN2 on equal terms. Relative "
        "KASH affinities are not known here. Cytosol indexes envelope "
        "sites without moving membrane proteins."
    )
    anchored: Stock = reads_amount(U)
    nesprin: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    capture = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    couple = cycle(rate=capture * anchored * nesprin,
                   per_cycle=[move(1, anchored, site), spend(1, nesprin)], publish_extent=True)
    uncouple = cycle(rate=off * site, per_cycle=[move(1, site, anchored), form(1, nesprin)])


nesprin = cell.stock(cytosol, "available_syne1_sets", U)
# Anchored SUN2 keeps its policy in l01_sun2 and free sites theirs in
# l12_syne1. Free nesprin-1 is drawn here and by the TMEM258 hold in
# l12b_tmem258_syne1, so its one policy is published here.
parts: tuple[Component, ...] = (
    KashCoupling(anchored=anchored, nesprin=nesprin, site=sites).named(
        "l12b_syne1_sun2_coupling"),
    Access(pool=nesprin).named("l12b_available_syne1_access"),
)
# Compare docked kinesin-1 and nesprin-2G cable sites at fixed lamin A and
# SUN2 as free nesprin-1 varies, then at fixed nesprin-1 as SUN2 varies.
# Each site and each motor-bearing state holds one set of each. A closed
# nesprin-1 pulse, absent by default.
start: dict[Stock, Quantity] = {nesprin: 0 * U}
