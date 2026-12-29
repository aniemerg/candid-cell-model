"""A PCGF5–AUTS2 cohort diverts RING1A from H2A writing.

CPX-7581 Description (inferred) reports suppressed ligase activity and
EP300 recruitment. Gao et al., doi:10.1038/nature13921, found these
behaviors with PCGF5 and RING1B. Transferring the qualitative effect to
RING1A is a hypothesis. No ubiquitination assigned to the transient
assembly intermediate. Count scaffolds committed to the activating route
without resolving the phosphorylation step or (0) multiplicities.

Add 0.5 U PCGF5–AUTS2 alongside RYBP and CKIIA2 sets. The same free RING1A
can assemble with PCGF6 or PCGF2. Only uncommitted scaffolds dissociate
during this interval. Completed sets retain RING and partner stocks with
or without p300. The shared donor for K27 marking remains buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_ck2a2 import ck2a2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pcgf6 import ring1
from runs.contributions.l07_rybp import rybp
from runs.contributions.l07_yaf2 import activating_variant
from runs.nuclear_inventory import cell, nucleus


class CoreCapture(Component):
    source = "CPX-7581. Assume 1 T capture at unit inputs and 2 T lifetime as for PCGF6."
    ring: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    associate = cycle(
        rate=capture * ring * partners,
        per_cycle=[spend(1, ring), spend(1, partners), form(1, scaffold)],
    )
    dissociate = cycle(
        rate=release * scaffold,
        per_cycle=[spend(1, scaffold), form(1, ring), form(1, partners)],
    )


pcgf5 = cell.stock(nucleus, "pcgf5_auts2", U)
core = cell.stock(nucleus, "ring1_pcgf5_auts2", U)
assembled = cell.stock(nucleus, "prc15_ring1_rybp_ck2a2", U)
bound = cell.stock(nucleus, "prc15_ring1_rybp_ck2a2_p300", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pcgf5, core, assembled, bound)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=pcgf5).named("pcgf5_access"),
    RemodelerAccess(pool=core).named("ring1_pcgf5_access"),
    CoreCapture(ring=ring1, partners=pcgf5, scaffold=core).named("ring1_pcgf5_capture"),
    *activating_variant("7581", core, rybp, ck2a2, assembled, bound),
)
