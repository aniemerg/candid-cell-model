"""P53801. PMID 23678037 Src association and tyrosine-dependent
NIS interaction. PMID 21844185 primary thyroid uptake. Transfer
surface trafficking only to an optional polarized thyroid cohort.
Use the PAX8-supplied NIS pool. Compare Na entry and pendrin iodide
export. One NIS per complex. Basal retrieval remains independent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_ap2b1 import enzyme
from runs.contributions.l11_nis import mobile, surface
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PbfMark(MitfKinase):
    source = (
        "Use pit-localized Src as effective kinase for one PBF "
        "tyrosine mark at 1/(U² T). Assume stable during the pulse."
    )


class NisCapture(InhibitorBinding):
    source = (
        "Assume phospho-PBF competent for uptake selection. Borrow "
        "1/(U T) encounter and 0.5/T escape. Approximate bound NIS "
        "as transport-inactive pending return to the AP1 pool."
    )


class NisRetrieval(Component):
    source = "Borrow 0.25/T basal NIS retrieval scale. Assume rapid reuse of phosphorylated PBF."
    held: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    entry = parameter(0.25 / T, nonnegative=True)
    retrieve = cycle(rate=entry * held, per_cycle=[move(1, held, mobile), form(1, marked)],
                     publish_extent=True)


pbf, marked, held = (
    cell.stock(cytosol, name, U) for name in ("surface_pttg1ip", "surface_py_pttg1ip", "py_pttg1ip_nis")
)
parts: tuple[Component, ...] = (
    PbfMark(enzyme=enzyme, before=pbf, after=marked, atp=atp_c, adp=adp_c),
    NisCapture(inhibitor=marked, partner=surface, bound=held),
    NisRetrieval(held=held, mobile=mobile, marked=marked),
    Access(pool=surface).named("surface_nis_access"),
    Access(pool=held).named("pttg1ip_nis_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pbf, marked, held)}
