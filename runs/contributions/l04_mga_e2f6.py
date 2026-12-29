"""E2F6:DP1 joins MGA:MAX, taking MAX from the MYC and MNT dimers.

Reactome R-HSA-8953115 (release 99, nucleoplasm): E2F6:TFDP1 binds
MGA:MAX. Ogawa et al. 2002 (Science 296:1132, PMID 12004135): a
complex with chromatin modifiers that occupies E2F- and
Myc-responsive genes in G0 cells. That complex holds E2F6 with DP1
and the MGA:MAX pair among others. The abstract gives no affinity,
stoichiometry or rate.

New stock. MGA had none. Free nuclear MGA is declared here with one
supply and one loss, and nowhere else. Supply is zero by default, a
quiescent-cell cohort, as for the other context-specific factors.

Reused stocks. E2F6:DP1 is the pool of l07_e2f6, which blocks distal
E2F sites and so lowers the CDC6 allocation. Free MAX is the pool of
l04_mnt, whose one policy is in l05_mir93_locus, and which the MNT,
MXD1, MXI1, MYC-family and MYCN dimers all compete for.

Model. One MGA takes one free MAX into a reversible pair, the
heterodimer the complex contains. One E2F6:DP1 then joins that pair,
giving the G0 complex, and both return on release. No promoter
occupancy is given to the complex: the event is the binding, and the
genes it occupies are not resolved here.

Which partner limits, and what sees it. MGA limits while its supply
is small, and free MAX once MGA exceeds it. The consequence runs
through MAX, which is this cell's busiest dimer partner: every
MGA:MAX pair is one MAX that cannot make an MNT:MAX repressor, an
MXD1 or MXI1 dimer, a MYC-family dimer at the miR-9-3 locus or a
MYCN:MAX pair, so both the repressing and the activating E-box
routes thin together, and the ODC1 E-box sees less. On the other
side, each E2F6:DP1 taken into the complex is one that is not
blocking a distal E2F site, so the CDC6 allocation of l07_e2f6
rises: sequestration of E2F6 and sequestration of MAX pull in
opposite directions on the two gene sets the paper names. Count each
complex once in MGA, MAX and E2F6:DP1 totals.

Assumed. A 1:1 MGA:MAX pair and one E2F6:DP1 per pair, with the
1/(U T) contact and 2 T residence used for other nuclear pairs:
the association is measured, the rates are not. The chromatin
modifiers of the complex, the other members Ogawa reports, and its
occupancy of E2F- and Myc-responsive genes are not represented:
unknown here, not zero, and the complex is therefore a sink for its
partners rather than a repressor in its own right. A 10 T lifetime
for free MGA follows other free nuclear factors; paired MGA is
exempt. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_mnt import max_free
from runs.contributions.l07_e2f6 import factor as e2f6
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MgaMaxPairing(NucleosomeContact):
    source = (
        "R-HSA-8953115; PMID 12004135: the G0 complex contains MGA with "
        "MAX. Assume a 1:1 pair, 1/(U T) contact and 2 T residence, as "
        "for other nuclear pairs. No measured affinity."
    )


class E2f6Joining(NucleosomeContact):
    source = (
        "R-HSA-8953115; PMID 12004135: E2F6:TFDP1 binds MGA:MAX. One "
        "E2F6:DP1 per pair. Assume the same 1/(U T) contact and 2 T "
        "residence. The order of assembly is not resolved."
    )


mga, pair, complexed = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_mga", "mga_max", "e2f6_dp1_mga_max",
))
# Free MAX keeps its one policy in l05_mir93_locus. E2F6:DP1 gains a
# second draw here, so its one policy is added in its owner's file,
# l07_e2f6. Pairing and loss draw free MGA, and release and E2F6
# joining draw the pair: both are owned here. The complex is drawn only
# by its own release.
parts: tuple[Component, ...] = (
    synthesis(mga, 0 * U / T, source="Optional quiescent-cell MGA input, zero by default."),
    degradation(mga, 0.1 / T, source=(
        "Assume a 10 T lifetime for free MGA, as for other free nuclear "
        "factors. Paired MGA is exempt.")),
    MgaMaxPairing(reader=mga, free=max_free, bound=pair).named("l04_mga_max_pairing"),
    E2f6Joining(reader=e2f6, free=pair, bound=complexed).named("l04_e2f6_mga_max_joining"),
    RemodelerAccess(pool=mga).named("l04_free_mga_access"),
    RemodelerAccess(pool=pair).named("l04_mga_max_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
