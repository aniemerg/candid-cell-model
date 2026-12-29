"""GP-Q9Y697-0044571. New ISC core complexes take mtACP from the shared pool.

PMID 24971490 is the primary evidence behind this NFS1 annotation for
[2Fe-2S] cluster assembly. l01_niaufx already counts assembled dimeric
machinery, with two copies of each listed participant, and builds one
cluster per T at 2 U each of iron and cysteine. Its supply of assembled
complexes is one lumped rate, so nothing upstream could limit it.

The acyl carrier protein NDUFAB1 is one of those participants, and the
same matrix pool is reserved two at a time by complex I in l10_acp,
visited for fatty acid processing there, and taken into the MALSU1
anti-association module in l03_malsu1. Here a separate cohort of core
complexes that still lack their carriers takes two NDUFAB1 each and
joins the assembled pool of l01_niaufx.

Another component sees the competing use. A cohort of carrier-free
complexes draws down free NDUFAB1, so fewer carriers are left for
complex I sets and for protecting stalled 39S, while scarce carrier
leaves the cohort unassembled and holds back [2Fe-2S] supply to
aconitase maturation, METTL17, NDUFV2, NDUFS7 and the rest. The
existing lumped supply in l01_niaufx is kept, so the default cell is
unchanged and this cohort starts empty.

Limits. The abstract was not re-read for a rate, and no association
constant is known for carrier addition to the core, so the rate below
is assumed. Carrier acylation state is not resolved, as in l10_acp.
Implemented, not executed.

UPB-O14561-Q9HD34 (UniProtKB 2026_04, records PMID 31664822 and
34824239) pairs LYRM4/ISD11 with NDUFAB1 in this same machinery: the
physiological form is NFS1 with LYRM4 and acyl-NDUFAB1, and the
carrier engages NFS1 through LYRM4. The reported consequence is a
lifetime one. NFS1 is destabilized when the carrier or LYRM4 is
missing, so the desulfurase is held up by the engagement rather than
merely bound by it (direction recalled with the UniProt record, the
reports were not re-read here, and no half-life for the carrier-free
form is measured). The cohort below stands for that NFS1-LYRM4 form
before acyl-carrier addition; LYRM4 is not resolved as its own stock,
so the cohort absorbs its supply. Its loss had been set equal to the
assembled complex, which contradicts the reported destabilization, so
it is now four times faster: a 5 T mean life against 20 T. The factor
is an assumed, replaceable sensitivity choice; only its direction is
supported. The cohort is still supplied at zero, so the reference
cell is unchanged. Wherever it is supplied, another component now
sees the difference: cores retired before carrier addition never
take their two NDUFAB1, so less carrier is withheld from complex I
sets and the MALSU1 anti-association pair, while fewer complexes
reach the assembled pool and its [2Fe-2S] output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_acp import free as carrier
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarrierAddition(Component):
    source = (
        "Two NDUFAB1 per dimeric core, matching the two copies per "
        "participant counted in l01_niaufx. Assumed 0.2/(U U T), the "
        "pair reservation scale l10_acp uses for complex I, so the two "
        "demands compare directly at equal free carrier. No measured "
        "association rate. The carrier leaves with the complex at the "
        "existing l01_niaufx retirement."
    )
    incomplete: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    joining = parameter(0.2 / (U * U * T), nonnegative=True)
    complete = cycle(
        rate=joining * incomplete * carrier * carrier,
        per_cycle=[move(1, incomplete, assembled), spend(2, carrier)], publish_extent=True,
    )


incomplete = cell.stock(matrix, "isc_core_without_acp", U)
parts: tuple[Component, ...] = (
    CarrierAddition(incomplete=incomplete, carrier=carrier,
                    assembled=active).named("l03_isc_core_acp_addition"),
    Access(pool=incomplete).named("l03_isc_core_without_acp_access"),
    synthesis(incomplete, 0 * U / T, source="Optional cohort of carrier-free ISC cores."),
    degradation(
        incomplete, 0.2 / T,
        source=(
            "Assumed 5 T mean life, four times the 0.05/T loss l01_niaufx "
            "gives the assembled complex. Direction from UPB-O14561-Q9HD34 "
            "(PMID 31664822, 34824239): NFS1 is destabilized without "
            "LYRM4-bound acyl-NDUFAB1. The factor is a replaceable "
            "sensitivity choice, not a measured apo half-life."
        ),
    ),
)
# Free NDUFAB1 keeps its policy in l10_acp and the assembled pool its
# supply and loss in l01_niaufx. Illustrative: pulse one U of carrier-free
# cores and compare [2Fe-2S] output with complex I sets and protected 39S.
start: dict[Stock, Quantity] = {incomplete: 0 * U}
