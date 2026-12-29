"""Assembled EVC delivery and retention in a primary cilium.

P57679 row 317985 (IDA). PMC4560068 reports loss of ciliary EVC/EVC2
despite preserved total proteins in Wdr35-deficient cells. Use basal
peripheral IFT-A as a proxy for WDR35/IFT121 availability. PMID 24582806
distinguishes EFCAB7-IQCE tethering near the base from entry itself.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_cplane import localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EvcPosition(Component):
    source = (
        "Assume a stable EVC:EVC2 pair during the pulse. Entry uses "
        "rapidly reusable peripheral IFT-A. Only tethered pairs count "
        "as positioned for signaling. No inference of SMO activation."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    # Assume 1 T each for pairing, transport and tethering at unit
    # partners. Borrow slow 0.25/T release scale from CPLANE.
    assembly = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    assemble = cycle(rate=assembly * first * second,
                     per_cycle=[spend(1, first), spend(1, second), form(1, pair)])
    enter = flow(source=pair, target=mobile, rate=transit * basal * pair, publish_total=True)
    localize = cycle(rate=binding * mobile * sites,
                     per_cycle=[spend(1, mobile), spend(1, sites), form(1, positioned)])
    detach = cycle(rate=release * positioned,
                   per_cycle=[spend(1, positioned), form(1, sites), form(1, mobile)])


evc = cell.stock(cytosol, "available_evc", U)
evc2 = cell.stock(cytosol, "available_evc2", U)
pair = cell.stock(cytosol, "evc_evc2", U)
mobile = cell.stock(cilium, "mobile_evc_evc2", U)
sites = cell.stock(cilium, "efcab7_iqce_sites", U)
positioned = cell.stock(cilium, "tethered_evc_evc2", U)
route = EvcPosition(first=evc, second=evc2, pair=pair, basal=localized,
                    mobile=mobile, sites=sites, positioned=positioned)
parts: tuple[Component, ...] = (route,)
# Add 1 U of each partner and 0.5 U sites with the CPLANE pulse.
# Each partner total includes free, pair, mobile and positioned.
start: dict[Stock, Quantity] = {s: 0 * U for s in (evc, evc2, pair, mobile, sites, positioned)}
