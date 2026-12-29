"""R-HSA-6809254, MTMR8 binds MTMR9. This cell keeps both myotubularin
cohorts preassembled: l03_mtmr6 supplies an MTMR6:MTMR9 complex and
l09_mtmr8 supplies accessible MTMR8, which says in its own source that
it does not allocate the MTMR6-bound MTMR9. So the adaptor they share
was never a pool and could not limit either. This makes it one and
assembles both pairs from it.

The free partner that becomes limiting is MTMR9, the catalytically dead
adaptor: one pool feeds the MTMR6 pair and the MTMR8 pair, so taking it
for one leaves less for the other. The competing reactions that see it
are their phosphatase reactions on the same lipids: MTMR6:MTMR9 turns
late endosomal PI(3,5)P2 and PI3P over against PIKFYVE in l03_mtmr6,
while MTMR8 works on the SPG11 patch PI3P and the same PI(3,5)P2 in
l09_mtmr8, so the adaptor decides which compartment's lipid is drained
and therefore how much PI3P is left for the WIPI and sorting routes
that read it.

Both free subunits and the adaptor are supplied at zero by default, so
the existing preassembled comparisons are unchanged until a cohort is
supplied. MTMR7, which also pairs with MTMR9 (l10_mtmr7), is left as it
is: resolving its pairing too would need the same treatment there.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_mtmr6 import active as pair_six
from runs.contributions.l06_bap1_core import CoreAssembly
from runs.contributions.l09_mtmr8 import enzyme as pair_eight
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdaptorPairing(CoreAssembly):
    source = (
        "R-HSA-6809254 with PMID 22647598 as its reference, as "
        "recalled and not re-read here: MTMR9 binds MTMR8 as it binds "
        "MTMR6 and MTMR7, raising their activity and stability "
        "without contributing a phosphatase site of its own. No "
        "association rate is reported. Borrowed: the 1/(U T) capture "
        "of the shared complex assembly in l06_bap1_core, itself the "
        "scaffold-contact scale of this cell. Assumed: one adaptor per "
        "phosphatase, no dissociation once paired, and no preference "
        "between MTMR6 and MTMR8 at equal amounts, which no "
        "measurement here separates. The pairs formed are the same "
        "stocks the two modules already supply, so their activities "
        "and lifetimes are unchanged."
    )


# Owned here: free MTMR9 and the two free phosphatases. The assembled
# pairs keep their owners (l03_mtmr6, l09_mtmr8) with the supplies and
# lifetimes there.
adaptor, six, eight = states = tuple(
    cell.stock(cytosol, label, U) for label in ("free_mtmr9", "free_mtmr6", "free_mtmr8")
)
parts: tuple[Component, ...] = (
    AdaptorPairing(enzyme=adaptor, subunit=six, core=pair_six).named("l06_mtmr9_mtmr6_pairing"),
    AdaptorPairing(enzyme=adaptor, subunit=eight, core=pair_eight).named("l06_mtmr9_mtmr8_pairing"),
    Access(pool=adaptor).named("l06_free_mtmr9_access"),
    *(part for s, name in ((adaptor, "MTMR9"), (six, "MTMR6"), (eight, "MTMR8")) for part in (
        synthesis(s, 0 * U / T, source=f"Optional free {name} cohort. The pairs are otherwise preassembled."),
        degradation(s, 0.05 / T, source=f"Borrow the 20 T lifetime the paired {name} form uses."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
