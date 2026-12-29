"""EB2-bound HAX1 speeds release of talin-attached beta1 tails.

UPB-O00165-Q15555 (UniProtKB 2026_04, O00165 SUBUNIT). PMID 26527684
(Liu 2015, cultured skin keratinocytes and mouse epidermis): quantitative
proteomics found HAX1 with EB2 and not EB1. Knocking down either one
stabilized focal adhesions and impaired epidermal migration, and the
authors conclude that adhesion turnover needs the EB2:HAX1 association.
EB2 itself did not change microtubule dynamic instability, so the pair
is treated as cargo of growing ends, as l01_mapre2 treats EB2:MAP4K4
(PMID 25490267). PMIDs 10760273 and 15339924 place HAX1 with cortactin,
PKD2 and G alpha 13 at the cell cortex. They are not modeled here.

Reconcile locations: only the cytosolic, cortex-accessible HAX1 pool of
l01_hax1 meets EB2. Mitochondrial HAX1 is outside this count.

The state that matters is the pair. The responding unit is one talin
bound beta1 tail of l12_krit1, the adhesion proxy already used by the
matrix and Rap1 routes. Released tails return to the pool that ICAP1,
kindlin and ARF5-dependent uptake draw on. No enzyme downstream of the
pair is identified in the source. The effective rate absorbs it.

HAX1 held by EB2 is unavailable to open Kv3.3 (l01_hax1), and EB2 held
by HAX1 is unavailable to MAP4K4. That exclusivity on one EB2 dimer is
assumed. The source does not map the two sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_hax1 import adapter
from runs.contributions.l01_mapre2 import eb2
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_krit1 import attached, tail, talin
from runs.contributions.l12_tuba1b import interface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EbTwoHax(SkaPairing):
    source = (
        "PMID 26527684 association in keratinocytes, direct contact not "
        "established. Assume one HAX1 per EB2 dimer with the 1/(U T) "
        "capture and 0.5/T release that l01_mapre2 uses for MAP4K4. "
        "Hepatocyte HAX1 copies (1.65e5 per cell, PMID 35579278 EV2 "
        "Table 3 row 1981) include the mitochondrial pool and set no U."
    )


class AdhesionRelease(Component):
    source = (
        "Direction measured by knockdown in PMID 26527684. No rate is "
        "reported in the abstract. Assumed: 1/(U T) at saturating growing "
        "ends, three times total release at 1 U pair against the 0.5/T "
        "spontaneous detachment of l12_krit1, with the 1 U half-scale for "
        "ends borrowed from l01_mapre2. The pair acts repeatedly and is "
        "retained. Without ends, EB2 or HAX1 this route is silent."
    )
    pair: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    talin: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    disassemble = cycle(
        rate=turnover * pair * attached * ends / (1 * U + ends),
        per_cycle=[spend(1, attached), form(1, tail), form(1, talin)],
        publish_extent=True,
    )


pair = cell.stock(cytosol, "eb2_hax1", U)
# EB2, HAX1 and attached tails keep the one policy each already has.
parts: tuple[Component, ...] = (
    EbTwoHax(first=eb2, second=adapter, pair=pair).named("l12b_eb2_hax1_pairing"),
    AdhesionRelease(pair=pair, ends=interface, attached=attached, tail=tail,
                    talin=talin).named("l12b_eb2_hax1_adhesion_release"),
)
# Compare attached beta1 tails and ARF5-dependent uptake after equal
# adhesion and microtubule pulses as HAX1 or EB2 varies. Count the pair
# in both the EB2 and HAX1 totals. Tail and talin totals are unchanged.
start: dict[Stock, Quantity] = {pair: 0 * U}
