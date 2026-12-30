"""Q9BVM4 RHEA:16961, PMID 20110353 recombinant human GGACT.
Supply only the free gamma-glutamyl-epsilon-lysine isodipeptide
after proteolysis, excluding intact protein and alpha-linked cargo.
Track one lysyl equivalent into SLC25A29 transport and one glutamyl
equivalent into ATP-dependent OPLAH. Cyclization itself uses no ATP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l06_oplah import cyclic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CrosslinkRecovery(Component):
    source = (
        "Assume soluble cytosolic access and dilute isodipeptide. "
        "Borrow CHAC2 0.5/(U T) cyclic product formation scale "
        "without sharing its glutathione specificity."
    )
    enzyme: Stock = reads_amount(U)
    link: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    cleavage = parameter(0.5 / (U * T), nonnegative=True)
    recover = cycle(rate=cleavage * enzyme * link,
                    per_cycle=[move(1, link, lysine), form(1, ring)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_ggact", U)
link = cell.stock(cytosol, "gamma_glutamyl_epsilon_lysine", U)
# GGACT (UniProt Q9BVM4, RHEA:16961) supplies the cytosol pool read by CrosslinkRecovery.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "GGACT", enzyme, 0.05 * U / T,
    source='Borrow 0.5 U CHAC2 steady amount.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    CrosslinkRecovery(enzyme=enzyme, link=link, lysine=lys_c, ring=cyclic),
    *expression_birth.parts,
    degradation(enzyme, 0.1 / T, source="Borrow 10 T CHAC2 lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0.5 * U, link: 0 * U}
start.update(expression_birth.start)
