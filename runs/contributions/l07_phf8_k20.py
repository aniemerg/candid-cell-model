"""K4me3-directed PHF8 competes with L3MBTL1 for unbridged H4K20me1.

R-HSA-5423117 uses precursor K21. PMID 20622854 identifies H3K4me2/3
recruitment and K20me1 removal on promoter subsets. Select K4me3
in an interphase pulse. Assume docked PHF8 is unavailable to the
existing free-enzyme K9 route and samples the bulk K20 pool locally.
No cell-cycle transition inferred.

Compare a K4me3 pulse to the same amount retained in K4me0 at equal
PHF8. Follow L3MBTL1 bridges, compaction and SETD8 remethylation.
Each dock retains one mark and one enzyme. Count two K20 positions
per bridge. One K20 oxidation yields an unmodified site, formaldehyde,
succinate and CO2 for one oxygen and 2-oxoglutarate. The original
K9 route retains its buffered oxygen approximation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kdm2a_cpg import IslandOxidation
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import enzyme, me3, released
from runs.contributions.l07_prdm2 import k20
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, nucleus


class Phf8Contact(NucleosomeContact):
    source = "PMID 20622854. Borrow 1/(U T) capture and 2 T reader residence."


class K20Removal(IslandOxidation):
    source = (
        "PMID 20622854. Borrow KDM2A 0.5/T saturating activity and 1 U "
        "midpoints. Map input and output to K20me1 and K20me0. "
        "Assume rapid nuclear exchange and buffered Fe(II)."
    )


bound = cell.stock(nucleus, "phf8_k4me3_interphase", U)
start: dict[Stock, Quantity] = {bound: 0 * U}
parts: tuple[Component, ...] = (
    Phf8Contact(reader=enzyme, free=me3, bound=bound),
    K20Removal(bound=bound, di=h4k20me1, mono=k20, keto=carbon.keto,
               oxygen=oxygen, succinate=carbon.succinate, gas=carbon.gas, carbon=released),
    RemodelerAccess(pool=enzyme).named("phf8_access"),
    RemodelerAccess(pool=h4k20me1).named("h4k20me1_access"),
    # The docked pool is now also spent by the CDK1-dependent ejection of
    # l06b_phf8_cdk1, R-HSA-2245218 from the same PMID 20622854, which
    # clears this interphase complex at mitotic entry. Detachment here and
    # that ejection both draw on it, so it needs one shared ceiling,
    # declared with the stock. No import of that module is added here.
    RemodelerAccess(pool=bound).named("phf8_k4me3_docked_access"),
)
