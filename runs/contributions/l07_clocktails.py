"""Histone turnover at the optional SIRT1 clock promoter.

R-HSA-9961808, Doi et al. Cell S0092867406004442 Fig 4B, and PMID
18662547. Borrow mouse CLOCK preference for H3K14 over K9 and
SIRT1-dependent promoter deacetylation. Only K538-acetylated pairs
without bound CRY write histones. Assume rapid exchange of contacted
H3 tails with the shared population. K9ac contributes to BRD4 binding.
H4 positions are unresolved. Use an optional extra H4 tail equivalent
per competent site outside the position-specific bulk H4 inventory.
Do not infer a particular H4 lysine or repeated writing of the same site.

Supply equal 0.001 U site and H4 cohorts, CLOCK dimers and finite
nuclear donor. Compare equal NAD with or without available SIRT1.
Track gross K14 writing versus NAD-driven removal and recovery of
K538 sites. Free and acetylated K14 sum to four U. H4 marked plus
available remains the size of the extra cohort. Every gross event
spends a donor even if SIRT1 subsequently removes the mark.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_clockac as clock, l07_saga as saga, l07_sirt1 as s
from runs.contributions.l07_k18 import donor, coa
from runs.contributions.l07_tftc import k14_free, k14_ac
from runs.nuclear_inventory import cell, nucleus


class ClockTails(Component):
    source = (
        "R-HSA-9961808. At 1 U donor and four U H3 assume 0.3/T per "
        "occupied enzyme for K14, half for K9. Assume the latter rate "
        "for H4 at the reference 0.001 U extra cohort. Ratios unmeasured."
    )
    enzyme: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    secondary: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    primary_ac: Stock = reads_amount(U)
    secondary_ac: Stock = reads_amount(U)
    tail_ac: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * T), nonnegative=True)
    k14 = cycle(
        rate=activity * enzyme * substrate * (primary / (4 * U)),
        per_cycle=[spend(1, primary), spend(1, substrate), form(1, primary_ac), form(1, product)],
        publish_extent=True,
    )
    k9 = cycle(
        rate=activity * enzyme * substrate * (secondary / (8 * U)),
        per_cycle=[spend(1, secondary), spend(1, substrate), form(1, secondary_ac), form(1, product)],
        publish_extent=True,
    )
    h4 = cycle(
        rate=activity * enzyme * substrate * (tail / (0.002 * U)),
        per_cycle=[spend(1, tail), spend(1, substrate), form(1, tail_ac), form(1, product)],
        publish_extent=True,
    )


class K14Reset(s.H4K16Turnover):
    source = "PMID 18662547. Extrapolate promoter K14 removal to exchanged tails using H4 kinetics."


tail = cell.stock(nucleus, "sirt1_clock_extra_h4", U)
tail_ac = cell.stock(nucleus, "sirt1_clock_extra_h4_ac", U)
start: dict[Stock, Quantity] = {tail: 0 * U, tail_ac: 0 * U}
writer = ClockTails(
    enzyme=clock.modified, primary=k14_free, secondary=saga.k9_free, tail=tail,
    primary_ac=k14_ac, secondary_ac=saga.k9_ac, tail_ac=tail_ac, substrate=donor, product=coa,
)
erase = K14Reset(
    enzyme=s.sirt1, modified=k14_ac, available=k14_free, cofactor=s.nad,
    released=s.nicotinamide, acetyl_product=s.acetyl_adpr,
)
parts: tuple[Component, ...] = (writer, erase)
