"""R-HSA-9007283. CBX3 and PRC1.6 join E2F6-DP1 as E2F6.com-1.

Measured. Ogawa 2002 (PMID 12004135, Science) purified a complex
from G0 cells that occupies E2F- and Myc-responsive genes and
contains, besides E2F6 and TFDP1, the HP1 gamma product of CBX3, a
euchromatic histone methyltransferase, MGA and MAX, and the RING1,
RING2, YAF2, PCGF6 and L3MBTL2 subunits that make up the
non-canonical PRC1.6 core. Reactome lists EHMT1, L3MBTL2, MAX,
PCGF6 and YAF2 for this event, with no stoichiometry. The quiescent
context is part of the result: the complex was characterised in G0.

Not measured here: any rate or constant, the order of assembly, and
the stoichiometry of any subunit.

What is new, and why it belongs here. l07_e2f6 owns preformed
E2F6-DP1 units and blocks CDC6 promoters with them, and it says in
as many words that it assumes no recruitment of a particular
Polycomb core. l04_cbx3 owns free CBX3 and has it read H3K9me2
dyads. l07_pcgf6 owns the PCGF6 partner sets, the RING1A pool and
the H2A target of the non-canonical PRC1.6 writer, and my slot's
earlier work added several ncPRC1 variants that draw on them. The
three arms had never been put together. Here one E2F6-DP1 unit takes
one CBX3, and that pair then takes one PCGF6 partner set, giving the
assembled E2F6.com-1. Both steps are reversible and return their
partners.

What becomes limiting, and who sees it. Three free partners in turn.
Free CBX3 first: every pair here holds one away from H3K9me2 reading
in l04_cbx3 and from the ADNP-CHD4 trimer of l07_chahp_gamma, and
that pool had only one claimant before this change, so its one
allocation policy was added to its owner with it. PCGF6 partner sets
second: every assembled complex holds one away from the ncPRC1.6
variants that build on l07_pcgf6 and so away from its H2AK119
writing. E2F6-DP1 units third: a unit inside this complex is not
blocking a CDC6 promoter, so the CDC6 route of l07_e2f6 sees fewer
blocked sites, which is the competing reaction the event question
asks about.

Borrowed. The l07_esbaf45 1/(U T) capture and 2 T residence for both
steps, this cell's standard pairing scale, applied equally so that
the order in the code carries no claim about the order in the cell.
Ogawa 2002 reports a purified complex, not kinetics.

Assumed. One CBX3 and one PCGF6 set per E2F6-DP1 unit, and assembly
in that order; nothing in the evidence settles either. The PCGF6 set
stands for the RING1, RING2, YAF2 and L3MBTL2 subunits together, as
l07_pcgf6 already lumps them, and MGA, MAX and the EHMT1
methyltransferase are not resolved as separate partners here, so
they are unknown, not zero; MAX in particular has a stock in l04_mnt
that this file does not draw on, which would be the first thing to
add. The assembled complex is not given a repressive activity of its
own: this change resolves the association the event names and the
competition it creates, and what E2F6.com-1 then does at
E2F-responsive promoters stays with l07_e2f6's own blocking route.
The G0 context is not imposed on the cell; both partner pools start
at zero in their own modules, which is what keeps it conditional.

Conditional on a quiescent cohort: E2F6-DP1 units, free CBX3 and the
PCGF6 sets all start where l07_e2f6, l04_cbx3 and l07_pcgf6 put them,
so nothing assembles by default. Compare the pair, the assembled
complex, blocked CDC6 promoters, H3K9me2 reading and H2AK119
writing at fixed E2F6-DP1 across free CBX3, and again across PCGF6
sets, which separates the two steps. Count one E2F6-DP1 unit in each
of the pair and the assembled state, one CBX3 in both, and one PCGF6
set in the assembled state, all returned on dissociation.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_cbx3 import reader as cbx3
from runs.contributions.l07_e2f6 import factor as e2f6
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pcgf6 import pcgf6
from runs.nuclear_inventory import cell, nucleus


class ComOneAssembly(BAF45Binding):
    source = (
        "R-HSA-9007283, PMID 12004135: a G0 complex containing E2F6, TFDP1, "
        "HP1 gamma and the non-canonical PRC1.6 subunits. One partner per "
        "step, reversible, both returned on dissociation. Borrow the "
        "l07_esbaf45 1/(U T) capture and 2 T residence for both steps; the "
        "paper reports a purified complex and no kinetics."
    )


pair, assembled = states = tuple(cell.stock(nucleus, key, U) for key in (
    "e2f6_dp1_cbx3", "e2f6_com1",
))
# E2F6-DP1 units keep their one policy in l07_e2f6 and the PCGF6 partner sets
# theirs in l07_pcgf6. Free CBX3 had only one claimant until this change, so
# its one policy was added to its owner l04_cbx3 with it. Of the two stocks
# declared here the pair has two spenders, its own release and the second
# capture, so it takes a policy; the assembled complex has one.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=pair).named("l07b_e2f6_cbx3_pair_access"),
    ComOneAssembly(scaffold=e2f6, partner=cbx3, assembled=pair).named("l07b_e2f6_cbx3_capture"),
    ComOneAssembly(scaffold=pair, partner=pcgf6, assembled=assembled).named("l07b_e2f6_com1_assembly"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
