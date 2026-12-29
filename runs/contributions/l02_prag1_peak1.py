"""UPB-Q86YV5-Q9H792. PRAG1 (SgK223) dimerizes and takes PEAK1
(SgK269) into a heterotypic scaffold, away from its own route.

PMID 29079850 (Patel et al. 2017, Nat Commun; crystal structure of
the SgK223 pseudokinase domain with its adjacent N- and C-terminal
helices, plus interface mutants): the regulatory helices form a fold
that assembles a high-affinity dimer, SgK223 and SgK269 form homo-
and hetero-oligomers, and interfaces on the pseudokinase domain are
required for self-assembly into large open-ended oligomers. The
authors state that this assembly is how the two scaffolds regulate
signalling output. No dissociation constant is given in the
abstract, and neither pseudokinase has catalytic activity.

Coded here: two free PRAG1 make one dimer, and a dimer captures one
available PEAK1 of l12_peak1. A PEAK1 in that heterotypic scaffold
is not the free scaffold Src marks on Tyr635, so less phospho-PEAK1
is made and less TNS3 with its beta1 tail is occupied: PRAG1 supply
lowers that route without touching Src. The PEAK1 pool now has a
policy in its owner and is shared between the two.

Not coded: the large open-ended oligomers beyond the dimer, which
need a chain-length convention this cell has no counterpart for, and
the signalling outputs attributed to them. They are unknown here,
not zero. Nothing is phosphorylated by either partner. PRAG1 is
absent by default, so the l12_peak1 route is unchanged without it.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_peak1 import free as peak1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PseudokinaseDimer(Component):
    source = (
        "PMID 29079850 high-affinity dimer through the N- and C-terminal "
        "regulatory helices. Assume 0.5/(U T) for unordered pairs, the "
        "scale l05_anchoring uses for its own pairing, and a 20 T dimer "
        "residence for 'high affinity', ten times the 2 T default this "
        "cell assumes for ordinary contacts. Both assumed; no Kd given."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.05 / T, nonnegative=True)
    pair = cycle(rate=encounter * free * free,
                 per_cycle=[spend(2, free), form(1, dimer)], publish_extent=True)
    split = cycle(rate=release * dimer, per_cycle=[spend(1, dimer), form(2, free)])


class HeterotypicScaffold(SkaPairing):
    source = (
        "PMID 29079850 hetero-oligomer formation. Assume one PEAK1 per "
        "PRAG1 dimer, 1/(U T) encounter and the 2 T residence l12_peak1 "
        "assumes for its own contacts. Larger oligomers are not counted."
    )


prag1, dimer, hetero = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_prag1", "prag1_dimer", "prag1_dimer_peak1",
))
parts: tuple[Component, ...] = (
    Access(pool=prag1).named("l02_prag1_free_access"),
    Access(pool=dimer).named("l02_prag1_dimer_access"),
    PseudokinaseDimer(free=prag1, dimer=dimer).named("l02_prag1_dimerization"),
    HeterotypicScaffold(first=dimer, second=peak1, pair=hetero).named("l02_prag1_peak1_scaffold"),
    synthesis(prag1, 0 * U / T, source="Conditional cytoplasmic PRAG1 supply. Assumed."),
    degradation(prag1, 0.05 / T, source="Assume a 20 T free lifetime, matching the dimer residence."),
)
# Dimer counts two PRAG1; hetero counts two PRAG1 and one PEAK1.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
