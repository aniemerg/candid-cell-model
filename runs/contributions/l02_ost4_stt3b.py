"""P0C6T2 OST4. One free OST4 pool for both catalytic branches.

Human cryo-EM structures of OST-A and OST-B (PMID 31831667) place
one OST4 beside the catalytic subunit in each complex. In human
cells OST4 depletion destabilizes both STT3A- and STT3B-containing
complexes and lowers N-glycosylation (PMID 23606741). No rate or
copy number is taken from either.

l02_dad1 pairs free OST4 with STT3A for OST-A. The OST-B set of
l02_ddost was only a preloaded pool. Here free STT3B takes one OST4
from that same pool, then one oxidoreductase subunit, MAGT1 or
TUSC3 without telling them apart, to give the OST-B set that
l02_ddost docks onto RPN2:DAD1:DDOST and RPN1:TMEM258. OST4 is thus
the limiting cofactor shared by both branches. The consumers are
cotranslational transfer by OST-A and posttranslocational transfer
on skipped sites and ERAD clients by OST-B in l02_ost. Unpaired
STT3B is lost, so scarce OST4 also shortens its lifetime.

Binding order is illustrative. Count OST4 across free, both pairs
and every downstream assembly, and STT3B across free, pair, set
and downstream OST-B forms. Arrivals are optional inputs at zero.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_dad1 import ost4
from runs.contributions.l02_ddost import OstDock, branch_b
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OstBPairing(OstDock):
    source = (
        "Assumed. One stable docking event per step at 1/(U T), the "
        "scale l02_dad1 uses for the STT3A:OST4 pair, so the two "
        "catalytic subunits split OST4 by abundance alone."
    )


stt3b, pair, oxidoreductase = states = tuple(cell.stock(cytosol, "er_" + name, U) for name in (
    "stt3b", "stt3b_ost4", "ost_b_oxidoreductase",
))
parts: tuple[Component, ...] = (
    OstBPairing(subunit=stt3b, partners=ost4, channel=pair).named("l02_ost_b_catalytic_pair"),
    OstBPairing(subunit=pair, partners=oxidoreductase,
                channel=branch_b).named("l02_ost_b_oxidoreductase_docking"),
    *(part for label, subunit in (("stt3b", stt3b), ("oxidoreductase", oxidoreductase)) for part in (
        Access(pool=subunit).named("l02_ost_b_" + label + "_access"),
        synthesis(subunit, 0 * U / T, source="Optional ER membrane delivery."),
        degradation(subunit, 0.05 / T, source="Borrow the 20 T free lifetime used for free STT3A."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
