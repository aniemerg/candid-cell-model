"""R-HSA-9913333. Restrict laminin-221 to a neuromuscular junction
context (PMC2064083). Transfer the laminin alpha2 LG4 interaction
with matriglycan (PMID 27526028) from 211 to 221 assuming accessible
alpha2, sufficient calcium and no beta-chain effect. Use the free
221 trimer before nidogen capture. Select ligand-first attachment.

Compare 211 anchoring across beta2 supply. Count one 221, one DAG1
pair in both new states and one dystrophin in anchored only. Follow
the l02_dgc_nidogen allocation and cortical filament approximation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dgc_ligands import DGCPartnerAccess
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_sspn import surface
from runs.contributions.l12_dystrophin import ActinAnchor, linker, filament
from runs.contributions.l12_laminin221 import secreted
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SynapticLamininContact(MatrixContact):
    source = "PMID 27526028. Borrow 211 association 1/(U T) and 10 T residence."


docked = cell.stock(cytosol, "sarcolemma_dag1_laminin221", U)
anchored = cell.stock(cytosol, "actin_anchored_dgc_laminin221", U)
parts: tuple[Component, ...] = (
    DGCPartnerAccess(pool=secreted).named("laminin221_dag1_nidogen_access"),
    DGCPartnerAccess(pool=docked).named("laminin221_dgc_access"),
    SynapticLamininContact(receptor=surface, matrix=secreted, bound=docked, release=0.1 / T),
    ActinAnchor(surface=docked, linker=linker, tracks=filament,
                anchored=anchored).named("dgc_anchor_laminin221"),
)
start: dict[Stock, Quantity] = {docked: 0 * U, anchored: 0 * U}
