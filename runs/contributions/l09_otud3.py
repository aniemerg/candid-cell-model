"""Q5T2D3. PMID 23827681 Fig 1, isolated OTUD3 cleaves
Lys6- and Lys11-linked dimers. Compare monomer recovery into
UBA1 and UBA6 at fixed enzyme with competing free dimers.
No direct action on cyclin conjugates inferred. Count two Ub
per free or held dimer and one OTUD3 per occupied complex.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_stambpl1 import K63Recovery
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OtuDimerCleavage(K63Recovery):
    source = (
        "Reuse only the reversible binding and 2 Ub hydrolysis "
        "stoichiometry. Assume buffered water and active cysteine. "
        "Use matched 1/(U T) capture, 0.5/T escape and 1/T turnover "
        "to isolate competition. No relative efficiency inferred."
    )


active = cell.stock(cytosol, "available_otud3", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("otud3_access"),
    synthesis(active, 0.1 * U / T, source="Assume unit free steady state without substrate."),
    degradation(active, 0.1 / T, source="Borrow 10 T lifetime from AMSH-LP with bound protection."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
dimers = {linkage: cell.stock(cytosol, f"free_{linkage}_diub", U) for linkage in ("k6", "k11")}
for linkage, chain in dimers.items():
    bound = cell.stock(cytosol, f"otud3_{linkage}_diub", U)
    parts += (
        OtuDimerCleavage(enzyme=active, chain=chain, bound=bound,
                         monomer=ubiquitin).named(f"otud3_{linkage}"),
        Access(pool=bound).named(f"otud3_{linkage}_access"),
    )
    start.update({chain: 0 * U, bound: 0 * U})


# OTUD3 (UniProt Q5T2D3, GO:0004843) supplies the cytosol pool read by OtuDimerCleavage.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "OTUD3", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
