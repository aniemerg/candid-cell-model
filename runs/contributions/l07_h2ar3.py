"""R-HSA-5205820. PRMT6 access to mature H2A R3 during histone exchange.

PMID 18079182 supports methylation capacity. Select exposed soluble
substrate as an illustrative limit. Use displaced dimers as a proxy for
exposure, assuming rapid mixing among four canonical H2A equivalents.
R3 labels track the same histones through deposition without adding
dimers or resetting a modified site on repeat eviction. No assumption
that methylation affects chaperone binding or SRCAP directly.

At fixed PRMT6, higher NAP1L1 refill shortens the window for first
transfer. Bound PRMT6 is unavailable to H4R3 and H3R2 until release.
Resolve one methyl per label, leaving further R3 chemistry unspecified.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_h2ar11 import R11Transfer
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt6 import prmt6
from runs.contributions.l10_srcap import displaced
from runs.nuclear_inventory import cell, nucleus


class ExposedR3(Component):
    source = "Assume 1/(U T) encounter at full exposure and 2 T residence as for H4R3."
    sites: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=k * enzyme * sites * (accessible / (4 * U)),
                 per_cycle=[spend(1, sites), spend(1, enzyme), form(1, held)])
    release = cycle(rate=off * held, per_cycle=[form(1, sites), form(1, enzyme), spend(1, held)])


bare = cell.stock(nucleus, "h2ar3_free", U)
held = cell.stock(nucleus, "prmt6_h2ar3", U)
mono = cell.stock(nucleus, "h2ar3me1", U)
parts: tuple[Component, ...] = (
    ExposedR3(sites=bare, enzyme=prmt6, accessible=displaced, held=held),
    R11Transfer(complexed=held, donor=sam, spent=sah, enzyme=prmt6, marked=mono).named("prmt6_h2ar3"),
    RemodelerAccess(pool=held).named("prmt6_h2ar3_access"),
)
start: dict[Stock, Quantity] = {bare: 4 * U, held: 0 * U, mono: 0 * U}
