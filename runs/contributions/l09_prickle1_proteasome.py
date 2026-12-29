"""R-HSA-4608855. Ub-PRICKLE1 is cleared on the shared cytosolic proteasome.

Reactome R-HSA-4608855 (release 99, within "Asymmetric localization of PCP
proteins"): Ub-PRICKLE1 is degraded by the proteasome. PMID 19379695
(Narimatsu et al. 2009, abstract read; mouse Smurf1/2 mutants and cultured
cells): the Par6-engaged Smurfs target Prickle1 for ubiquitin-dependent
degradation, and losing them leaves Prickle1 mislocalized rather than
cleared. No rate constant is reported.

l09_smurf_prickle1 builds the tagging reaction and says in its own text that
the tagged protein "is held for proteasomal loss (R-HSA-4608855), which is
not built here": `ub_prickle1` had no exit, so a PRICKLE1 pulse ended as a
permanent tagged pile. This module is that exit and nothing else. It
declares no protein pool: the cargo is l09_smurf_prickle1's `ub_prickle1`
and the service is the finite `free_proteasome_capacity` of l09_turnover,
whose declaration, start and sharing policy stay there.

How the amount available to the next consumer changes, and what competes
with reuse. Two ways.

1. The cargo. While `ub_prickle1` only accumulated, each tagged PRICKLE1
   was still counted as PRICKLE1 material; now it leaves as peptide
   equivalents. Degradation competes with the reuse routes upstream in
   l09_smurf_prickle1, where the PRICKLE1:DVL2 pair can part (0.5/T) and the
   assembled complex can fall back, both returning PRICKLE1 to the membrane
   pool for another round. Capture here is irreversible, so a faster
   proteasome shifts the balance away from re-pairing and frees the DVL2 of
   l06_dvl2 for FZD6, PIP5K1B and KLHL12 for good rather than transiently.

2. The service. Slots are reused: Process returns one slot to
   `free_proteasome_capacity` per completion. During a PRICKLE1 load those
   slots are taken from the other clients drawing on the same pool, the ACTB
   cohort of l09_turnover, the extracted ERAD clients of l09_erad and the
   tagged SMAD7 of l09_axin1, through the proportional grant already
   published there. That competition for reuse is the point of the finite
   pool, not an extra assumption here.

Released partners. The slot goes back to the free pool at processing
(l09_turnover's Process). The tagging partners, DVL2, PARD6A and SMURF1, are
already released at transfer in l09_smurf_prickle1 and so are not in the
cargo. The one ubiquitin package the cargo carries leaves with it in the
peptide equivalents: no recharging of the l09_fem1a donor is inferred, the
same bookkeeping l09_usp26 states for the SMAD7 chains.

Borrowed, not measured: the 0.5/(U T) encounter coefficient of l09_erad's
Delivery and the 0.75/T completion of l09_turnover's Process, both
illustrative. Assumed: that the tagged protein needs no extraction or
segregase step before capture, unlike an ERAD client, and that one PRICKLE1
occupies one slot and yields one parent equivalent of peptide. Unresolved in
the source: chain linkage and length, the lysines used, and whether a DUB
reverses the tag, so no rescue arm is built; if one is added it belongs on
`ub_prickle1` beside this delivery and would need the shared policy there.

PRICKLE1 starts empty with no supply, so this route is silent in the default
cell. Compare, across a PRICKLE1 pulse, peptide equivalents here, free DVL2,
and the slots left for ACTB, ERAD and SMAD7. Count one PRICKLE1 and one
package in each occupied slot. Implemented, not executed. Illustrative, not
a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_smurf_prickle1 import tagged
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrickleDelivery(Delivery):
    source = (
        "R-HSA-4608855 and PMID 19379695 for the step. Borrow the l09_erad "
        "encounter coefficient, 0.5/(U T). Assume no extraction step is "
        "needed for this soluble membrane-associated cargo."
    )


class PrickleProcessing(Process):
    source = (
        "Borrow the l09_turnover completion rate, 0.75/T, and its reuse of "
        "the slot. Peptide material is counted in PRICKLE1 equivalents, with "
        "no peptide lengths or yields assigned."
    )


# The slot pool keeps its declaration, start and sharing policy in
# l09_turnover; the tagged cargo keeps its declaration and start in
# l09_smurf_prickle1, where it is the only pool spent by this module.
occupied = cell.stock(cytosol, "proteasome_prickle1", U)
products = cell.stock(cytosol, "prickle1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    PrickleDelivery(extracted=tagged, available=free,
                    occupied=occupied).named("l09b_deliver_prickle1"),
    PrickleProcessing(bound=occupied, free=free,
                      products=products).named("l09b_process_prickle1"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U, products: 0 * U}
