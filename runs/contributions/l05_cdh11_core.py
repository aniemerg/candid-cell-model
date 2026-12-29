"""R-HSA-9761421, PMIDs 29110486 and 25466890. Use the
canonical CDH11 tail. Assume p120 binding first and alternative
CTNNB1 or JUP occupancy second, without claiming a required order.
Retain one of each in the corresponding l05_cdh11_alpha sites.
Carry translated chains from l05_cdh11_export through a provisional
CDH1-like cleavage as for CDH11v. Assume stable mature cadherin.

At fixed p120 and shared coat, vary canonical transcript relative
to variant. Compare CTNNA1 docking and ANGPTL4-driven beta release.
Count one p120 per anchored or fully occupied core and one cadherin
through all surface states. CDH1 shares the three free adaptors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_p120 import p120
from runs.contributions.l05_cdh11_alpha import beta_site, gamma_site
from runs.contributions.l05_cdh11_export import golgi
from runs.contributions.l05_cdh11v_capture import ProdomainRemoval, furin
from runs.contributions.l06_ank3 import beta
from runs.contributions.l06_procdh1 import gamma
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailCapture(Component):
    source = "Borrow CDH1 unit encounter, 4 T p120 residence and 2 T beta residence for either distal partner."
    tail: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * tail * adaptor, per_cycle=[move(1, tail, occupied), spend(1, adaptor)],
                 publish_extent=True)
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, tail), form(1, adaptor)])


held, peptide, mature, surface, anchored = states = tuple(
    cell.stock(cytosol, "cdh11_" + name, U)
    for name in ("furin_bound", "prodomain", "golgi_mature", "surface", "surface_p120")
)
parts: tuple[Component, ...] = (
    ProdomainRemoval(pro=golgi, enzyme=furin, held=held, mature=mature, peptide=peptide).named("cdh11_cut"),
    SurfaceDelivery(arrived=mature, exposed=surface).named("cdh11_surface_delivery"),
    TailCapture(tail=surface, adaptor=p120, occupied=anchored, off=0.25 / T).named("cdh11_p120"),
    TailCapture(tail=anchored, adaptor=beta, occupied=beta_site).named("cdh11_ctnnb1"),
    TailCapture(tail=anchored, adaptor=gamma, occupied=gamma_site).named("cdh11_jup"),
    Access(pool=anchored).named("cdh11_p120_access"),
    Access(pool=gamma_site).named("cdh11_gamma_site_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
