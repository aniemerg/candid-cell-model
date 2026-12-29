"""ACAT1 acetylates PDP1, the negative effect of OPR-P24752-Q9P0J1.

The signed edge alone gives no mechanism, so the step is taken from the
primary record. Fan et al. 2014, Mol Cell 53:534-548, PMID 24486017, show
that mitochondrial ACAT1 (P24752) acts as an acetyltransferase on PDP1
(Q9P0J1) at K202, that this acetylation reduces PDP1 association with the
PDHA1 subunit of the pyruvate dehydrogenase complex, and that it lowers PDC
activity; SIRT3 reverses it. The record cited by the packet (PMID 34289383)
reports the same direction for ACAT1 on PDH activation. Measured: the
enzyme-substrate pair, the acetyl donor, the site, the compartment, and the
sign of the effect on PDC. Assumed: both rate constants below and the one
acetyl group per PDP1 chain used for bookkeeping.

What changes over time: free matrix PDP1 is converted to an acetylated form
that the phosphatase route cannot use, at a rate set by active ACAT1 and
matrix acetyl-CoA. What another component sees: runs.contributions.l03_pdpr
reads free_pdp1 both for PDPR heterodimer formation and in its competent
phosphatase term, so less PDP1 means slower recovery of phosphorylated_pdc
to active_pdc, which in runs.contributions.l03_pdk4 is the enzyme of
pyruvate oxidation and therefore of matrix acetyl-CoA supply. Since the
acetyl donor is that same acetyl-CoA pool, this closes a negative loop:
acetyl-CoA accumulation slows its own production through PDP1. Material use
is accounted on both sides, acetyl-CoA to CoA with the acceptor conserved
between the free and acetylated forms, and ACAT1 is retained.

ACAT1 abundance and its tetramer are owned by runs.contributions.l03_acat1
and are only read here, so this file adds no second supply or loss for it.
The thiolase reaction in that file and this transferase reaction are
separate activities of the same protein, which is why the tetramer is read
rather than consumed.

Note on exercise: l03_pdpr starts free_pdp1 at 0 U and directs its own
comparison to add 1 U, and no file supplies PDP1, so this route carries flux
only in a cohort where PDP1 is present. The rate is a product of pools, so
an empty pool gives zero and nothing divides by it.

Implemented and not executed in this run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_acat1 import active as acat1_tetramer
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l03_pdpr import pdp1
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Pdp1Acetylation(Component):
    """ACAT1-catalyzed acetyl transfer onto PDP1, and its reversal.

    No kcat or Km for the ACAT1 transferase activity on PDP1 was located; the
    thiolase kinetics in l03_acat1 are for a different reaction and are not
    reused as if they applied here. The transfer constant 0.2/(U*U*T) is
    assumed: at 1 U tetramer and 1 U acetyl-CoA it modifies a fifth of the
    free PDP1 pool per T, slow enough that the l03_pdpr binding pulse at
    1/(U*T) still resolves, fast enough to matter over a run. The reversal
    is first order at 0.05/T and lumps SIRT3-dependent deacetylation, which
    Fan et al. report for this site; SIRT3 abundance and the NAD+ debit are
    not modeled, so that constant absorbs both, and the loop cannot report
    anything about NAD+ dependence. One acetyl group per chain is used for
    bookkeeping; the paper identifies K202 and does not exclude other sites.
    """

    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(0.2 / (U * U * T), nonnegative=True)
    reversal = parameter(0.05 / T, nonnegative=True)
    acetylate = cycle(
        rate=transfer * enzyme * free * donor,
        per_cycle=[move(1, free, acetylated), spend(1, donor), form(1, product)],
        publish_extent=True,
    )
    deacetylate = cycle(
        rate=reversal * acetylated,
        per_cycle=[move(1, acetylated, free)],
        publish_extent=True,
    )


acetylated = cell.stock(matrix, "acetyl_k202_pdp1", U)

parts: tuple[Component, ...] = (
    Pdp1Acetylation(
        enzyme=acat1_tetramer, free=pdp1, acetylated=acetylated,
        donor=acetyl_coa, product=coa,
    ).named("l03b_acat1_pdp1_acetylation"),
)
# Compare PDC recovery in l03_pdpr with the transfer constant at zero
# against the value above, at the same PDP1, PDPR and magnesium input.
# Acetylated chains count toward the PDP1 balance. Not run here.
start: dict[Stock, Quantity] = {acetylated: 0 * U}
