"""Zinc-bridged lactogenic binding of GH1 to the prolactin receptor.

P01241. The queue evidence (GO:0005131, GO:0070195, PMID 1549776) is the
1:2 hGH:GHR complex already held by l10_gh1_irs. The distinct step here
is the second receptor family the same hormone occupies. Compare at
fixed GH1 and PRL input, with and without bath zinc: IRS1 marking by
the GHR-JAK2 pair (less GH1 left), l12_prl.ready with its ZnT2 and
VAV2 readers (less free PRLR) and ZIP uptake (less bath zinc).

Count one GH1 and one Zn2+ in each occupied state, one PRLR in single
and two in paired. Extracellular cohorts use cytosol as bookkeeping
compartment as in l12_prl. Stop before internalization and before any
lactogenic signal from the GH1 pair. No PRLR signalling handle is
assigned to it. Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_zip4 import outside as zinc
from runs.contributions.l10_gh1_irs import gh1
from runs.contributions.l12_prl import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SomatotropinLactogenBinding(Component):
    source = (
        "Measured, PMID 2270485 (purified hGH and hPRLR ectodomain): "
        "50 micromolar ZnCl2 raises affinity about 8000-fold, one Zn2+ "
        "per complex, likely ligands hGH His18, His21, Glu174 and "
        "receptor His188. Zinc is not needed for hGH on its own "
        "receptor or for hPRL on PRLR, so only this route draws bath "
        "zinc. PMID 7984244 resolves the 1:1 site 1 complex. PMID "
        "8449901 (FDC-P1 cells carrying hPRLR, bell-shaped response) "
        "supports ordered capture of a second receptor. "
        "Borrowed: l12_prl capture 1/(U T) and off 0.5/T for both "
        "steps, with no measured affinity ratio to PRL transferred. "
        "Assumed: zinc loads the hormone face in rapid equilibrium, "
        "half occupancy at the l08_zinc 0.25 U pulse scale. The "
        "zinc-free route, 8000-fold weaker, is taken as zero. Zinc "
        "stays bridged until the last receptor leaves."
    )
    hormone: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.25 * U)
    # half > 0 keeps the divisor nonzero when the bath is empty.
    first = cycle(rate=capture * hormone * free * metal / (half + metal),
                  per_cycle=[move(1, hormone, single), spend(1, free), spend(1, metal)],
                  publish_extent=True)
    release = cycle(rate=off * single,
                    per_cycle=[move(1, single, hormone), form(1, free), form(1, metal)])
    second = cycle(rate=capture * single * free,
                   per_cycle=[move(1, single, paired), spend(1, free)], publish_extent=True)
    open_pair = cycle(rate=off * paired, per_cycle=[move(1, paired, single), form(1, free)])


single, paired = (cell.stock(cytosol, name, U) for name in (
    "gh1_zn_one_prlr", "gh1_zn_two_prlr"))
# Sharing policies stay with the owners: prlr_free in l12_prl, outside_gh1
# in l10_gh1_irs, external_zinc in l11_zip1. single is drawn only here.
parts: tuple[Component, ...] = (
    SomatotropinLactogenBinding(hormone=gh1, metal=zinc, free=receptor, single=single,
                                paired=paired).named("l08b_gh1_prlr_binding"),
)
# Empty by default. The route needs supplied GH1 and bath zinc together.
start: dict[Stock, Quantity] = {single: 0 * U, paired: 0 * U}
