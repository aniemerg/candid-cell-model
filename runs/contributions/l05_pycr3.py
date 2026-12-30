"""Q53H96 RHEA:14109. Model human cytosolic PYCR3 reducing L-P5C
with NADPH, buffering protons. Restrict to a finite cytosolic
P5C/GSA input without assuming matrix transport or copying PYCR2
substrate. Ignore the alternative NADH reaction for this pulse.

Borrow the recombinant human apparent NADPH Km of 0.045 mM
(PMID 36414121). The bisubstrate analysis with NADH does not
identify NADPH binding order. Treat 0.37 mM from PMID 23024808
as an alternate assay estimate. Under the same illustrative
1 U = 0.1 mM donor scale used by PYCR2, compare 0.45 vs 3.7 U.
At equal P5C vary free enzyme for EPRS1 charging and competing
thioredoxin reduction. Each proline costs one P5C and yields
one NADP+. Include free and charged proline in that balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_pat1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CytosolicP5C(Component):
    source = (
        "Assume separable saturation during initial reduction. "
        "Borrow 1/T maximal site turnover and 1 U P5C midpoint "
        "from PYCR2 without assigning product inhibition."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    apparent = parameter(0.45, within=(0.45, 3.7))
    reduce = cycle(rate=turnover * enzyme * substrate / (1 * U + substrate) * donor / (apparent * (1 * U) + donor),
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


active = cell.stock(cytosol, "active_pycr3", U)
p5c = cell.stock(cytosol, "p5c_and_glutamate_semialdehyde", U)
route = CytosolicP5C(enzyme=active, substrate=p5c, product=free, donor=nadph, spent=nadp)
# PYCR3 (UniProt Q53H96, RHEA:14109) supplies the cytosol pool read by CytosolicP5C.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "PYCR3", active, 0.025 * U / T,
    source='Maintain an illustrative 0.5 U of cytosolic sites.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime from EPRS1."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, p5c: 0 * U}
start.update(expression_birth.start)
