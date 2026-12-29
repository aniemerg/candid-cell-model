"""R-HSA-2533970. PMID 8223643 finds lower activity of
stromelysin and matrilysin than leukocyte elastase on recombinant
mouse nidogen. Transfer only the rank to human free NID1 and pool
the products by domain content. Compare laminin recruitment and
available protease for competing opticin or decorin inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_mmp7 import active as seven
from runs.contributions.l09_mmp3 import active as three
from runs.contributions.l09_nid1_elane import NidogenProcessing, nidogen, pair, g1, g2, g3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NidogenMmpCut(NidogenProcessing):
    source = (
        "Assume the ELANE ordering of early linker cleavage and later "
        "G3 disruption with the same 5 T residence but one quarter "
        "the ELANE association coefficient. The ratio is illustrative."
    )


parts: tuple[Component, ...] = (Access(pool=pair).named("nid1_g2_g3_access"),)
start: dict[Stock, Quantity] = {}
for label, enzyme in (("mmp3", three), ("mmp7", seven)):
    for name, substrate, residual, released in (("link", nidogen, pair, g1), ("g3", pair, g2, g3)):
        held = cell.stock(cytosol, f"matrix_nid1_{label}_{name}_held", U)
        start[held] = 0 * U
        parts += (NidogenMmpCut(enzyme=enzyme, substrate=substrate, bound=held,
                                 residual=residual, released=released, capture=0.25 / (U * T))
                  .named(f"nid1_{label}_{name}"),)
# Add second-stage complexes to the G2-G3 balance and both stages to enzyme totals.
