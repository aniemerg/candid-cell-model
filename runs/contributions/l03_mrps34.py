"""UP-P82930. MRPS34 holds the small mitoribosomal subunit together.

UniProt P82930 function: MRPS34 is required for mitochondrial
translation and maintains the stability of the small ribosomal subunit
and the 12S rRNA. PMID 28777931 (Lake, Thorburn and colleagues 2017,
abstract read; six subjects from four families with Leigh syndrome and
combined OXPHOS defects, with patient fibroblasts) shows that the
mutations lower MRPS34 protein and the synthesis of the mtDNA-encoded
OXPHOS subunits, that mitoribosome profiling and quantitative
proteomics attribute the translation defect to destabilization of the
small subunit and impaired monosome assembly, and that expressing
wild-type MRPS34 rescues it.

l03_mrps10 assembles the small subunit from MRPS10, MRPS33 and a
scaffold and then reuses it for matrix translation for good: the
subunit had no loss at all, so nothing could destabilize it and the
measured consequence of losing MRPS34 had no counterpart here. Here the
assembled subunit decays, taking its 12S rRNA with it, at a rate that
falls as free MRPS34 rises.

Another component sees matrix translation, and so every mtDNA-encoded
subunit of complexes I, III, IV and the ATP synthase, follow MRPS34
supply. A subunit lost this way is not recycled, so new ones need
MRPS10, MRPS33 and scaffold again, which draws on the same import
budget.

Limits. MRPS34 is a constituent of the particle, not a cap on it, so
protection is written as a factor on the decay rather than as a bound
state: that keeps every stabilized subunit available for translation,
at the cost of not tracking which particles hold the protein. The
paper reports the loss of the particle without a rate, so the hazard
and its midpoint are assumed. This decay is new in this cell and sets
the lifetime of the subunit pool, which previously had none. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_mrps10 import small
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SubunitStability(Component):
    source = (
        "PMID 28777931 for the destabilization and its direction; no "
        "rate is taken from it. The factor is read, not consumed and not "
        "bound, so a stabilized subunit still translates: scarcity shows "
        "only as faster loss of the particle. Assume a 0.05/T hazard "
        "with no MRPS34, the 20 T lifetime this cell gives unassembled "
        "matrix machinery, falling with a 1 U midpoint, so at the 1 U "
        "resting pool half of that hazard remains and the subunit lasts "
        "about 40 T."
    )
    factor: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    hazard = parameter(0.05 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    decay = cycle(rate=hazard * subunit * half / (half + factor),
                  per_cycle=[spend(1, subunit)], publish_extent=True)


factor = cell.stock(matrix, "free_mrps34", U)
# Measured: non-dividing primary human hepatocyte MRPS34 half-lives 168.538
# and 160.485 h (Mathieson et al., PMID 29449567, row 2788, gene-level; the
# replicate correlations there, 0.867 and 0.929, are the weakest of the rows
# used in this cell). Mean on a 10 min per T clock.
loss = 0.693147 / (164.5115 * 6 * T)
parts: tuple[Component, ...] = (
    SubunitStability(factor=factor, subunit=small).named("l03_mrps34_subunit_stability"),
    Access(pool=factor).named("l03_free_mrps34_access"),
    synthesis(factor, loss * (1 * U), source="Balance a unit free pool at the measured loss."),
    degradation(factor, loss, source="Measured hepatocyte half-life, PMID 29449567 row 2788."),
)
# Assembled subunits keep the shared draw of l03_mrps10, which this decay now
# also draws on, and translation there is untouched. Illustrative: lower
# MRPS34 and compare matrix translation products against the rate of new
# subunit assembly from MRPS10 and MRPS33.
start: dict[Stock, Quantity] = {factor: 1 * U}


# MRPS34 (UniProt P82930, GO:0003735) supplies the matrix pool read by SubunitStability.
# Combine matrix entry and maturation into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MRPS34", factor, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
