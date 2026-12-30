"""Q8TE49. PMID 23827681 purified OTU linkage panel identifies
Cezanne2 activity on K11 dimers. Restrict to free cytosolic dimers,
leaving APC/C-attached chains outside the substrate definition.
Vary OTUD7A to change free OTUD3 for K6 cleavage and monomer return
to both E1 enzymes. The held complex retains both ubiquitins.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_otud3 import OtuDimerCleavage, dimers, ubiquitin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active = cell.stock(cytosol, "active_otud7a", U)
held = cell.stock(cytosol, "otud7a_k11_diub", U)
# Match OTUD3 1/(U T) association, 0.5/T escape and 1/T
# cleavage to distinguish linkage selectivity from rate effects.
parts: tuple[Component, ...] = (
    OtuDimerCleavage(enzyme=active, chain=dimers["k11"], bound=held,
                     monomer=ubiquitin).named("otud7a_k11"),
    Access(pool=dimers["k11"]).named("free_k11_diub_access"),
    Access(pool=active).named("otud7a_access"),
    Access(pool=held).named("otud7a_k11_access"),
    synthesis(active, 0 * U / T, source="Optional cytosolic OTUD7A pulse."),
    degradation(active, 0.1 / T, source="Borrow free OTUD3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}


# OTUD7A (UniProt Q8TE49, GO:0004843) supplies the cytosol pool read by OtuDimerCleavage.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "OTUD7A", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
