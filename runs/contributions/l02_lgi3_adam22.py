"""Q8N145 LGI3. A third ligand on surface ADAM22.

Reactome R-HSA-5682802, under R-HSA-5682910, records LGI3 binding
ADAM22, ADAM23 and syntaxin-1. Its summary cites rat astrocyte and
cell-line work in which LGI3 appears to promote endocytosis (PMID
18628660) and neurite outgrowth (PMID 20162351). Exocytosis
regulation is IBA only. No affinity or rate is available.

Coded here: secreted LGI3 occupies the surface ADAM22 that LGI1
(l12_lgi1) and LGI4 (l02_lgi4_adam22) use. What is redistributed is
the receptor. An ADAM22 held by LGI3 is not available to LGI1, so
fewer LGI1:ADAM22 units reach PSD95-bound AMPA receptors.

Not coded: the syntaxin-1 contact. Syntaxin-1 is almost entirely
cytoplasmic and LGI3 is secreted or luminal, so where the two meet
is unresolved, and the endocytosis report is qualitative. Removal of
terminal syntaxin-1 by LGI3 is therefore unknown here, not zero.
ADAM23 has no stock. LGI3 arrival is conditional at zero. Count
ADAM22 across free and the three ligand-held forms.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lgi1 import ReceptorContact, receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Lgi3Contact(ReceptorContact):
    source = (
        "Assume one LGI3 per ADAM22 with the 1/(U T) binding and 2 T "
        "dwell used for LGI1 and LGI4, so the three ligands split "
        "the receptor by abundance alone. Relative affinities unknown."
    )


ligand, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_lgi3", "lgi3_adam22",
))
parts: tuple[Component, ...] = (
    Access(pool=ligand).named("l02_lgi3_access"),
    Lgi3Contact(scaffold=receptor, partner=ligand, assembled=pair).named("l02_lgi3_adam22"),
    synthesis(ligand, 0 * U / T, source="Conditional LGI3 secretion reaching this surface."),
    degradation(ligand, 0.1 / T, source="Assume a 10 T unbound extracellular lifetime, as for LGI4."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
