"""P47872 and PMID 32811827, human secretin:SCTR:Gs structure.
In a duct epithelial pulse vary extracellular secretin at matched
basolateral receptors and compare shared cyclase output. Bound
retains one peptide and receptor. Each exchange releases GDP and
beta-gamma and loads one GTP on G alpha. Leave hydrolysis, trimer
reassembly and cAMP production to their existing owners.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_glp1r import GlpReceptor, gs, partner, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecretinResponse(GlpReceptor):
    source = (
        "Pool peptide engagement in one reversible step. Borrow class B "
        "GLP1R 1 T residence, 1 T binding at unit peptide and exchange "
        "at 1/(U² T). Assume a stable mature surface cohort during the "
        "pulse and use a finite extracellular boundary aliquot."
    )


peptide = cell.stock(cytosol, "basolateral_secretin_outside", U)
receptor = cell.stock(cytosol, "basolateral_sctr", U)
bound = cell.stock(cytosol, "secretin_sctr", U)
parts: tuple[Component, ...] = (
    SecretinResponse(peptide=peptide, receptor=receptor, bound=bound, trimer=gs.trimer,
                     active=gs.active, partner=partner, gtp=gtp, gdp=gdp),
)
start: dict[Stock, Quantity] = {peptide: 0 * U, receptor: 0 * U, bound: 0 * U}
