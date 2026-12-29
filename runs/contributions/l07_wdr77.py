"""R-HSA-3215406. Build the unprimed nuclear PRMT5:WDR77 pool.

PMID 23071334 human structure supports four PRMT5 and four MEP50
(WDR77) per complex. Resolve paired subunits and dimers of pairs as
illustrative assembly intermediates. Upon final commitment output four
accessible subunit equivalents, since l07_h3r8 counts Thr5 and catalytic
sites individually. Ignore intersite cooperativity. The existing free
complex loss remains in subunit equivalents. No cytosolic redistribution.

At fixed PRMT5 vary WDR77 for CDK4 capture and subsequent H3R8 versus
COPRS-dependent H4R3 writing. Each pair holds one of each partner,
each half holds two and each downstream scaffold unit counts once.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_bhlhe22_pair import BhlhePair
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_h3r8 import scaffold
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MepAssociation(BAF45Binding):
    source = "Assume 1/(U T) association and 2 T residence as for CDK4 capture."


class HalfAssembly(BhlhePair):
    source = "Assume reversible pair dimerization on the same time scale."


class OctamerCompletion(Component):
    source = "Assume stable assembly with identical half-pair symmetry absorbed into 0.5/(U T)."
    half: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    complete = cycle(rate=k * half * half, per_cycle=[spend(2, half), form(4, sites)], publish_extent=True)


prmt5, wdr77, pair, half = (cell.stock(nucleus, name, U) for name in (
    "free_nuclear_prmt5", "free_nuclear_wdr77", "prmt5_wdr77_pair", "prmt5_wdr77_half_octamer",
))
parts: tuple[Component, ...] = (
    MepAssociation(scaffold=prmt5, partner=wdr77, assembled=pair),
    HalfAssembly(monomer=pair, dimer=half),
    OctamerCompletion(half=half, sites=scaffold),
    *(RemodelerAccess(pool=s).named("mep_access_" + s.key.replace(".", "_"))
      for s in (prmt5, wdr77, pair, half)),
    *(synthesis(s, 0 * U / T, source="Optional nuclear input.") for s in (prmt5, wdr77)),
    *(degradation(s, 0.1 / T, source="Borrow unprimed 10 T lifetime.") for s in (prmt5, wdr77)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (prmt5, wdr77, pair, half)}
