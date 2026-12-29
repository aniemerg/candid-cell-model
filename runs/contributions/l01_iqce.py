"""Resolve the preassembled tether input of l08_evc at the ciliary base.

Q6IPM2, Reactome R-HSA-5633051 and PMID 24582806. Mouse studies
support a distinct IQCE–EFCAB7 subcomplex and bridging of IQCE to
EVC2 through EFCAB7. Extrapolate to the human basal ciliary face.
Compare positioned EVC at matched ciliary entry with varying IQCE.
Both free sites and positioned pairs contain one of each tether
partner. Supply subunits in place of their preassembled equivalents.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_evc import route, sites
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class EvcTetherAssembly(Component):
    source = (
        "Assume one resident IQCE per accessible EFCAB7, 1 T pairing "
        "at 1 U and 4 T intrinsic residence borrowed from EVC binding. "
        "Assume occupied sites protected from splitting and 2/T access "
        "to vacant sites. No change in IFT-A delivery or kinase activity."
    )
    iqce: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    build = cycle(rate=route.binding * iqce * bridge,
                  per_cycle=[move(1, iqce, site), spend(1, bridge)])
    split = cycle(rate=route.release * site,
                  per_cycle=[move(1, site, iqce), form(1, bridge)])


iqce = cell.stock(cilium, "resident_iqce", U)
bridge = cell.stock(cilium, "available_efcab7", U)
parts: tuple[Component, ...] = (
    EvcTetherAssembly(iqce=iqce, bridge=bridge, site=sites),
    Access(pool=sites).named("vacant_evc_site_access"),
)
start: dict[Stock, Quantity] = {iqce: 0 * U, bridge: 0 * U}
