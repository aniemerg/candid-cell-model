"""R-HSA-3907292. Resolve ambiguous 322 and 512 labels against
PMID 16413178. The recombinant panel reports 332 and 511/521
among preferred alpha6beta1 ligands alongside 111. Model 332 on
its existing exposed extracellular pool and the four gamma1 trimers
on nidogen. Omit 411 absent a matched assembled surface cohort.
Use l12_laminin111's talin-engaged beta1 in the alpha6 context.

Compare BCAM capture and laminin-111 adhesion with each ligand
available separately. One trimer per occupied receptor retains
one talin and, for the gamma1 trimers, one nidogen. No additional
capture from another alpha partner or unassembled chains.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_bcam import matrix as ln521
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_laminin332 import secreted as ln332
from runs.contributions.l05_laminin211 import retained as ln211
from runs.contributions.l09_laminin511 import matrix as ln511
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin111 import attached
from runs.contributions.l12_nidogen221 import sites as ln221
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaSixContact(MatrixContact):
    source = (
        "Assume 2 T residence, 111 unit capture for preferred forms "
        "and half that for 211/221 as an illustrative rank only. Buffer ions."
    )


ligands = (ln211, ln221, ln332, ln511, ln521)
labels = ("211", "221", "332", "511", "521")
states = tuple(cell.stock(cytosol, "alpha6beta1_talin_ln" + name, U) for name in labels)
parts: tuple[Component, ...] = (
    Access(pool=ln511).named("retained_ln511_access"),
    *(AlphaSixContact(receptor=attached, matrix=ligand, bound=held, association=scale / (U * T))
      .named("alpha6_ln" + name)
      for name, ligand, held, scale in zip(labels, ligands, states, (0.5, 0.5, 1, 1, 1))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
