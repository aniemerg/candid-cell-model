"""Proteasomal loss of ubiquitinated SMAD3, against chain removal that
returns it.

R-HSA-2187382 (Reactome human release 99, "Degradation of
ubiquitinated SMAD3", BlackBoxEvent, event references PMID 15781469
and PMID 14701756; both are cultured-cell CHIP overexpression and
knockdown studies that report inverse scaling of basal SMAD3 with
CHIP abundance and give no rate constant). A BlackBoxEvent fixes the
inputs and outputs, not an equation, so every coefficient below is
borrowed or assumed and labelled.

The open end this closes. l09_stub1_smad3 already docks STUB1 (CHIP)
on unphosphorylated cytosolic SMAD3 and transfers one precharged
package, leaving `stub1_tagged_smad3` with no consumer; its own notes
hold that pool explicitly for this event. This element consumes it.

What another component sees. Destruction runs through the finite
cytosolic proteasome capacity of l09_turnover, shared with the ACTB
cohort there, the ERAD clients of l09_erad, the FEM1A clients of
l09_fem1a and the tagged receptor complex of l09b_tgfbr_degradation,
so a SMAD3 cohort in the queue lowers the slots those see while it is
processed and hands each slot back on completion. The reuse arm
returns material to the unphosphorylated SMAD3 pool of l07_smad7_pai,
which the receptor marks and which feeds the SMAD3:SMAD4 trimer and
the SERPINE1 promoter, so the split set here changes how much SMAD3
the trimer can see.

The question's competition, and the released partners. The tagged
pool counts one SMAD3 and one ubiquitin package. Chain removal
returns the factor to the free pool and sends one ubiquitin to the
free pool of l09_uba6, the same accounting the monoubiquitin brake in
l09_smurf2_smad3 uses for its removal step. Destruction consumes the
factor and counts peptide material in parent equivalents, so the next
consumer of SMAD3 sees nothing back from that arm. Which arm wins is
set by the ratio of the two rates, not by tagging alone.

One honest leak, replaceable. Ubiquitin carried into the protease on
the destruction arm is not returned to the free pool: proteasome-
associated deubiquitinases (USP14, UCHL5, PSMD14) strip the chain
before translocation and would recycle it, but the shared Process
component of l09_turnover counts only parent equivalents and forms no
ubiquitin. Crediting it needs a chain-length-aware Process, which
would change every client of that component.

Implemented and not executed. No run, import or test was performed
for this change.
"""

from cellmodel import (Component, Quantity, Stock, T, U, cycle, form, move,
                       parameter, reads_amount)
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_stub1_smad3 import tagged
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l07_smad7_pai import plain


class ChainRemoval(Component):
    """Deubiquitination of tagged SMAD3, competing with destruction.

    USP15 and USP11 act on the SMAD arm of this pathway, so the
    tagged factor is a branch point rather than a one-way queue; no
    deubiquitinase stock is declared here, so `removal` is an
    effective first-order rate absorbing DUB abundance, affinity for
    this client and chain length. 0.1 per T, a 10 T mean residence
    of the tagged pool, is assumed: slower than the 0.2 per T lumped
    removal l09_smurf2_smad3 uses for a single ubiquitin, because a
    polyubiquitin chain takes more removals, and slower than the
    0.5 per U per T delivery encounter so that destruction is the
    majority fate at the illustrative amounts. Setting it to zero
    recovers the pure destruction case, which is the comparison this
    element is built for.
    """

    source = __doc__
    tagged: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    removal = parameter(0.1 / T, nonnegative=True)
    revert = cycle(rate=removal * tagged,
                   per_cycle=[move(1, tagged, restored), form(1, released)],
                   publish_extent=True)


occupied = cell.stock(cytosol, "proteasome_ub_smad3", U)
products = cell.stock(cytosol, "ub_smad3_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    ChainRemoval(tagged=tagged, restored=plain, released=ubiquitin).named("l09b_smad3_chain_removal"),
    # Delivery borrows the 0.5 per U per T soluble-cohort encounter of
    # l09_erad; Process keeps the 0.75 per T completion of l09_turnover and
    # hands the slot back.
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l09b_deliver_ub_smad3"),
    p.Process(bound=occupied, free=p.free, products=products).named("l09b_process_ub_smad3"),
)
# Illustrative start: both new pools empty, so the cohort is fed only by the
# STUB1 route, which itself starts silent because active STUB1 starts empty
# in l02_dnaja2. The shared proteasome capacity, the free ubiquitin pool and
# the free SMAD3 pool keep their starting amounts with their owners. Compare
# the peptide equivalents, the restored SMAD3 and SERPINE1 occupancy with
# the removal rate at zero and with STUB1 supplied.
start: dict[Stock, Quantity] = {occupied: 0 * U, products: 0 * U}
