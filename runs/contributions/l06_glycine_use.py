"""Supply the optional glycine-limited ribosome cohort separately from
alanine waiting. Vary SHMT1-derived glycine at equal available carriers.
Each transfer recycles a tRNA-Gly and moves one intact engaged ribosome
to the existing alanine stage, carrying the incorporated glycine.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_glytrna import free, charged
from runs.contributions.l06_aars1 import waiting
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycineUse(Component):
    source = (
        "Human-GEM 2.2.0 MAR05138, RHEA:16014: l05_glytrna already owns "
        "ATP-dependent cytosolic GARS1 charging with AMP and PPi release. "
        "NCBI Gene 2617 describes dimeric GARS1, counted there by active "
        "sites. Here pool eEF1A delivery and eEF2 translocation, one GTP "
        "each. Assume one limiting glycine followed by alanine in this "
        "illustrative cohort only, factors buffered, no inferred stalls. "
        "Match l06_aars1 1/T passage at 0.5 U carrier and 1 U GTP."
    )
    loaded: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * loaded * before * donor,
                     per_cycle=[move(1, loaded, empty), move(1, before, after),
                                move(2, donor, spent), form(2, pi)], publish_extent=True)


before = cell.stock(cytosol, "glycine_waiting_80s", U)
elongation = GlycineUse(loaded=charged, empty=free, before=before, after=waiting,
                        donor=gtp, spent=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (elongation,)
start: dict[Stock, Quantity] = {before: 0 * U}
