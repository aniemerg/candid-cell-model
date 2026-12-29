"""UP-Q16795. Apo NDUFA9 takes its flavin before it can close the junction.

UniProt Q16795 (2026_04, read) gives the cofactor: NDUFA9 binds one FAD
per subunit, while the subunit itself is believed not to take part in
catalysis and is required for proper complex I assembly
(PMID 28671271, as the entry cites it). l03_ndufa9 uses free NDUFA9 to
close the junction between the membrane and matrix arms, with the
flavin absorbed into that stock, so the cofactor could not limit it.

Here a separate cohort of apo NDUFA9 takes one FAD from the matrix pool
that SLC25A32 fills and only then joins the free pool, as l03_etfdh,
l03_prodh2_fad, l03_acad8_fad and l03_ppox_fad do for their enzymes.

So flavin supply now reaches complex I assembly. With matrix FAD short,
loading waits behind SDHA flavinylation, ETF, ETFDH, FDXR, D2HGDH,
PRODH2 and PPOX, fewer loose junctions close, more new MT-ND1 is
retired by AFG3L2, and fewer complexes reach l10_complex_i, its NADH
oxidation and the salvage of l03_n_module_salvage. Conversely a large
apo cohort holds flavin away from those dehydrogenases.

The background supply of free NDUFA9 in l03_ndufa9 is kept, as for
those other cohorts, so the default cell is unchanged and the apo
cohort starts empty. Loss of the loaded subunit stays with l03_ndufa9,
which retires its flavin with it. Noncovalent binding and no release on
this timescale are assumed, as for PRODH2. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_ndufa9 import free
from runs.contributions.l03_slc25a32 import inside
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Ndufa9Flavinylation(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FAD and unit apo subunit, the "
        "slope used for ETFDH, FDXR, PRODH2 and PPOX. One flavin per "
        "subunit, as UniProt Q16795 records. No measured loading rate."
    )


apo = cell.stock(matrix, "apo_ndufa9", U)
parts: tuple[Component, ...] = (
    Ndufa9Flavinylation(precursor=apo, flavin=inside, bound=free).named("l03b_ndufa9_fad_loading"),
)
# Matrix FAD keeps its policy in l03_sdha and free NDUFA9 its supply and
# loss in l03_ndufa9. Illustrative: supply one U of apo subunit with
# loose junctions present and vary riboflavin input, then compare closed
# sets with SDHA flavinylation.
start: dict[Stock, Quantity] = {apo: 0 * U}
