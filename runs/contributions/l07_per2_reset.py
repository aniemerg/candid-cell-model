"""PER2 promoter capture competes with bulk histone and CLOCK resetting.

R-HSA-9860203, R-HSA-9860205 and R-HSA-9960053. Borrow CLOCK:SIRT1
interaction and promoter deacetylation from mouse (PMID 18662547)
and complex association from PMID 25309798. Select a phosphorylated
CLOCK:BMAL1 cohort as in l07_clockac. Lump promoter entry and K538
acetyl transfer, taking one H3K9ac, H3K14ac and H4K16ac equivalent
out of circulation. Estimate co-occurrence by independent fractions
of the four-U pools. No joint histone distribution is available.

Compare a complete triple-mark pulse with one lacking K14ac, moving
equal quantities from the corresponding free stocks. Follow available
SIRT1, NAD and CLOCK family output. Only the remaining promoters enter
the rapid ZNF704 calculation during reset. Count loaded, held and
primed once each for dimer, promoter and each histone position. Held
and primed retain SIRT1. A full reset consumes four NAD and returns
four acetyl-ADP-ribose equivalents, including the BMAL1 acetyl group.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_clock as clock, l07_sirt1 as s, l07_znf704 as znf
from runs.contributions import l07_saga as k9, l07_tftc as k14, l07_h4 as k16
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_k18 import donor, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TripleMarkEntry(Component):
    source = (
        "R-HSA-9860203. Assume 0.3/T per site at 1 U active pair, "
        "1 U donor and complete acetylation. Borrow CLOCK turnover. "
        "Retain the acetylated pair until SIRT1-mediated reset."
    )
    pair: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ac9: Stock = reads_amount(U)
    ac14: Stock = reads_amount(U)
    ac16: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    encounter = parameter(0.3 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=encounter * pair * site * substrate * (ac9 / (4 * U))
        * (ac14 / (4 * U)) * (ac16 / (4 * U)),
        per_cycle=[
            spend(1, pair), spend(1, site), spend(1, ac9), spend(1, ac14), spend(1, ac16),
            spend(1, substrate), form(1, product), form(1, loaded),
        ], publish_extent=True,
    )


class Per2Sirt(NucleosomeContact):
    source = "R-HSA-9860203. Reversible SIRT1 capture on the common reader scale."


class LocusReset(Component):
    source = (
        "R-HSA-9860205 and R-HSA-9960053. Assume K538 turnover first "
        "at SIRT1's H4 scale, then three sequential histone transfers "
        "lumped at one third throughput. Water and protons implicit."
    )
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    free9: Stock = reads_amount(U)
    free14: Stock = reads_amount(U)
    free16: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nam: Stock = reads_amount(U)
    adpr: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    reset_pair = cycle(
        rate=activity * held * nad,
        per_cycle=[spend(1, held), spend(1, nad), form(1, primed), form(1, nam), form(1, adpr)],
        publish_extent=True,
    )
    reset_tails = cycle(
        rate=activity * primed * nad / 3,
        per_cycle=[
            spend(1, primed), spend(3, nad), form(3, nam), form(3, adpr), form(1, enzyme),
            form(1, pair), form(1, site), form(1, free9), form(1, free14), form(1, free16),
        ], publish_extent=True,
    )


loaded = cell.stock(nucleus, "per2_ac_clock_ac3", U)
held = cell.stock(nucleus, "per2_ac_clock_ac3_sirt1", U)
primed = cell.stock(nucleus, "per2_clock_ac3_sirt1", U)
start: dict[Stock, Quantity] = {loaded: 0 * U, held: 0 * U, primed: 0 * U}
entry = TripleMarkEntry(
    pair=clock.clock_bmal1, site=znf.vacant, ac9=k9.k9_ac, ac14=k14.k14_ac, ac16=k16.h4k16_ac,
    substrate=donor, product=coa, loaded=loaded,
)
capture = Per2Sirt(reader=s.sirt1, free=loaded, bound=held)
reset = LocusReset(
    held=held, primed=primed, enzyme=s.sirt1, pair=clock.clock_bmal1, site=znf.vacant,
    free9=k9.k9_free, free14=k14.k14_free, free16=k16.h4k16_free,
    nad=s.nad, nam=s.nicotinamide, adpr=s.acetyl_adpr,
)
parts: tuple[Component, ...] = (
    entry, capture, reset,
    RemodelerAccess(pool=clock.clock_bmal1).named("clock_bmal1_access"),
    RemodelerAccess(pool=znf.vacant).named("per2_site_access"),
    RemodelerAccess(pool=k9.k9_ac).named("acetylated_k9_access"),
    RemodelerAccess(pool=k14.k14_ac).named("acetylated_k14_access"),
    RemodelerAccess(pool=held).named("per2_sirt1_access"),
)
