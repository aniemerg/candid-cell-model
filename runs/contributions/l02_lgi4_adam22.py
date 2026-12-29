"""Q8N135 LGI4. Which partner does secreted LGI4 take, and from whom?

Related event R-HSA-5682709 and its parent R-HSA-5682910 list LGI4
with ADAM22. Mouse nerve work (PMID 20220021) identifies axonal
ADAM22 as the receptor for Schwann-cell LGI4, borrowed here for the
human proteins. Human LGI4 loss impairs myelination (PMID 28318499,
GO:0031641 IMP). None of these gives an affinity or a rate.

LGI4 is recruited onto the same surface ADAM22 that cleft LGI1
uses in l12_lgi1. An occupied receptor cannot take LGI1, so less
LGI1:ADAM22 is left for the second step there, retention of
PSD95-bound AMPA receptors. The LGI4 pair is given no AMPA receptor
contact because that evidence is specific to LGI1. The myelination
signal downstream of LGI4:ADAM22 is not modeled.

LGI4 arrival is conditional at zero, standing for a glial source.
Hepatocytes hold only 2.5e3 total copies per cell (PMID 35579278,
estimated median of 3). That is an intracellular total for a
secreted protein and sets no extracellular amount. Count ADAM22
across free, LGI1-held and LGI4-held forms, and LGI4 across free and
receptor-held forms.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lgi1 import ReceptorContact, receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Lgi4Contact(ReceptorContact):
    source = (
        "Assume one LGI4 per ADAM22. Borrow the LGI1 contact of "
        "l12_lgi1, 1/(U T) binding and 2 T dwell, so the two ligands "
        "split ADAM22 by abundance alone. Their real relative "
        "affinity is unknown. ADAM23 and ADAM11 binding omitted."
    )


ligand, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "extracellular_lgi4", "lgi4_adam22",
))
parts: tuple[Component, ...] = (
    Access(pool=ligand).named("l02_lgi4_access"),
    Lgi4Contact(scaffold=receptor, partner=ligand, assembled=pair).named("l02_lgi4_adam22"),
    synthesis(ligand, 0 * U / T, source="Conditional glial LGI4 secretion reaching this surface."),
    degradation(ligand, 0.1 / T, source="Assume a 10 T unbound extracellular lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
