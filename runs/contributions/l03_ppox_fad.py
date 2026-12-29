"""GP-P50336-0006783. Apo PPOX takes its FAD from the matrix pool.

PMID 7713909 (Nishimura 1995, human PPOX cDNA expressed in COS-1 cells
and in vitro; abstract read) reports that the deduced protein carries a
conserved dinucleotide-binding sequence of flavin-containing proteins,
that the expressed protein has protoporphyrinogen oxidase activity
inhibited by acifluorfen, and that it reaches mitochondria at unchanged
size, so without a cleaved leader. UniProt P50336 records the FAD
binding from that study.

l03_ppox oxidizes protoporphyrinogen IX to the ring that ferrochelatase
metalates, and keeps FAD inside the active enzyme, so PPOX never drew on
the flavin pool. Here a separate cohort of newly arrived apoenzyme takes
one FAD from the matrix pool that SLC25A32 fills, and only then joins
the active enzyme, as l03_etfdh, l03_prodh2_fad, l03_acad8_fad and the
other flavoproteins of this cell already do.

So flavin supply now reaches heme synthesis. With matrix FAD scarce,
PPOX loading waits behind SDHA flavinylation, ETF, ETFDH, FDXR, D2HGDH
and PRODH2, fewer rings reach FECH, and less heme b is available to
l03_cyc1 and the holofrataxin route of l03_fech_frataxin.

The background active supply in l03_ppox is kept, as for those other
cohorts, so the default cell is unchanged, and the apo cohort starts
empty. Loss of the loaded enzyme stays with l03_ppox, which retires one
FAD with each retired chain. Noncovalent binding and no release on this
timescale are assumed, as for PRODH2. Niu PMID 35579278 EV2 Tab3 row
4519: 1.11e5 copies per hepatocyte, one flavin each at full loading,
not mapped to U. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_ppox import active
from runs.contributions.l03_slc25a32 import inside
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PpoxFlavinylation(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FAD and unit apoenzyme, the "
        "slope used for ETFDH, FDXR and PRODH2. One oxidized flavin "
        "retained per chain. No measured loading rate; PMID 7713909 "
        "gives the binding site, not a rate."
    )


apo = cell.stock(matrix, "apo_ppox", U)
parts: tuple[Component, ...] = (
    PpoxFlavinylation(precursor=apo, flavin=inside, bound=active).named("l03b_ppox_fad_loading"),
)
# Matrix FAD keeps its policy in l03_sdha and active PPOX its supply and
# loss in l03_ppox. Illustrative: supply one U of apoenzyme with
# protoporphyrinogen available and vary riboflavin input, then compare
# the ring reaching FECH with SDHA flavinylation.
start: dict[Stock, Quantity] = {apo: 0 * U}
