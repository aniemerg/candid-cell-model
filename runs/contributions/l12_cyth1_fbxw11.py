"""UniProt Q15438, PMID 29420262. Select free CYTH1 eligible for
SCF-FBXW11 proteasomal disposal. Require release from the membrane
before tagging. Keep existing basal loss on free molecules only,
assuming that background excludes this optional ligase cohort.

Compare PIP3 occupancy and ARF5 versus ARF6 exchange at matched
CYTH1 supply across FBXW11 inputs. Count one CYTH1 in tagged,
proteasome-bound and processed states alongside all free and
membrane states. Return shared proteasomes on processing.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l01_cyth1 import free as client
from runs.contributions.l09_fbxo17 import core, ScfAssembly, Tagging, donor, Delivery, Process, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


# Borrow SCF core binding 1/(U T), 2 T residence and one donor
# package per commitment at 1/(U² T). Degron exposure is implicit.
receptor, ligase, tagged, bound, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_fbxw11", "scf_fbxw11", "tagged_cyth1", "proteasome_cyth1", "cyth1_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    Access(pool=receptor).named("fbxw11_access"),
    synthesis(receptor, 0 * U / T, source="Optional cytosolic FBXW11 input."),
    degradation(receptor, 0.1 / T, source="Borrow FBXL22 unbound lifetime of 10 T."),
    ScfAssembly(core=core, receptor=receptor, active=ligase).named("assemble_fbxw11"),
    Tagging(ligase=ligase, donor=donor, client=client, tagged=tagged).named("tag_cyth1"),
    Delivery(extracted=tagged, available=free, occupied=bound).named("deliver_cyth1"),
    Process(bound=bound, free=free, products=products).named("process_cyth1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# FBXW11 (UniProt Q9UKB1) supplies the cytosol pool read by ScfAssembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "FBXW11", receptor, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
