"""R-HSA-6788516 NDUFV1 with [4Fe-4S] and FMN. Load the cofactors.

Reactome complex R-HSA-6788516 in R-HSA-611105: NDUFV1 P49821 with
one FMN and one [4Fe-4S] center (N3), the NADH site of complex I.
PMC3839705, cited in l03_ndufv1, supports both cofactors. That
module joins loaded NDUFV1 to its partner sets but nothing made the
loaded subunit, so the flavin and iron-sulfur pools could not limit
this step. NDUFS1 and NDUFV2 are already loaded from the shared
cluster pool in l03_ndufs1 and l03_ndufv2.

Here a pulse of imported apo NDUFV1 first receives N3 through the
late ISC machinery, two transferable [2Fe-2S] per center as for
METTL17 and NDUFS1, then takes its flavin, and only then enters
the existing loaded pool. The order is an accounting convention.
N-module assembly through l03_ndufv1 and l02_ndufaf2 then competes
with NDUFS1, NDUFV2 and the other cluster clients, and with the
matrix flavoenzymes.

Flavin source. No matrix FMN pool exists here and FMN entry into
human mitochondria has no assigned carrier. Matrix FAD from
SLC25A32 is cleaved to FMN and AMP by an FAD pyrophosphatase
activity shown in rat liver mitochondria (PMID 10903524). Borrowed.
The human enzyme is unassigned. Cleavage and insertion are lumped
into one step: one matrix FAD spent and one matrix AMP formed per
FMN loaded. Replaceable when a matrix FMN pool is modeled.

Closed pulse, as for NDUFV2 and NDUFS1. The apo cohort starts empty,
so the default cell is unchanged. Mathieson PMID 29449567 Data 2
row 2973, 109.271 and 114.417 h, pools all forms and is not applied
to intermediates. Each loaded NDUFV1 retains four Fe, four S and
one flavin, including after docking. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import LateCluster, machinery, small
from runs.contributions.l03_ndufv1 import loaded
from runs.contributions.l03_rars2 import amp
from runs.contributions.l03_slc25a32 import inside as fad
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class N3Center(LateCluster):
    source = (
        "Assumed, after l03_ndufs1. Two small clusters per [4Fe-4S] "
        "through the existing late ISC machinery, unit T wait at 2 U "
        "small clusters and 1 U machinery. Buffered reducing power."
    )


class FlavinInsertion(Component):
    source = (
        "Assumed. One T encounter at unit matrix FAD and unit "
        "cluster-loaded subunit, the slope used for FAD loading of "
        "ETFDH. FAD cleavage to FMN and AMP is not rate limiting. "
        "PMID 10903524 for the activity, rat liver mitochondria."
    )
    centered: Stock = reads_amount(U)
    fad: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    insert = cycle(
        rate=activity * centered * fad,
        per_cycle=[spend(1, centered), spend(1, fad), form(1, loaded), form(1, amp)],
        publish_extent=True,
    )


apo = cell.stock(matrix, "apo_ndufv1", U)
centered = cell.stock(matrix, "n3_loaded_ndufv1", U)
parts: tuple[Component, ...] = (
    N3Center(machinery=machinery, small=small, apo=apo, holo=centered).named("l03b_ndufv1_n3_loading"),
    FlavinInsertion(centered=centered, fad=fad, amp=amp,
                    loaded=loaded).named("l03b_ndufv1_fmn_loading"),
)
# Small clusters, matrix FAD and loaded NDUFV1 keep their owners'
# policies. Illustrative: pulse apo NDUFV1 with waiting partner sets
# and vary cluster supply or riboflavin input, then compare completed
# sets with NDUFS1 loading and SDHA flavinylation.
start: dict[Stock, Quantity] = {apo: 0 * U, centered: 0 * U}
