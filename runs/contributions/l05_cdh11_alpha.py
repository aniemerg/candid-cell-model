"""R-HSA-9761452. Straub et al. 2003 and Kiener et al. 2006
support alpha-catenin association via the CDH11 beta-catenin
binding region. Follow the event's p120-positive surface subset.
Lee et al. 2018 supports CDH11-JUP interaction. Alpha recruitment
on that branch is extrapolated from other cadherins. Assume one
CDH11, one CTNND1, either CTNNB1 or JUP, and at most one CTNNA1.

Redistribute catenins into the preassembled site pulses. At equal
CTNNA1 compare l12_ctnna1 homodimerization and l01_cdh1_actin
docking across CDH11 site amounts. Count one alpha per occupied
site and two per dimer. Assume stable cadherin cores. Hepatocyte
totals and turnover (PMIDs 35579278 and 29449567) do not resolve
junction occupancy, mobile fractions or hours/T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_ctnna1 import single
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CdhElevenDock(Component):
    source = "Borrow CDH1 0.3/(U T) capture and 0.3/T release for both alternatives. Keep p120 bound."
    site: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(0.3 / (U * T), nonnegative=True)
    off = parameter(0.3 / T, nonnegative=True)
    dock = cycle(rate=binding * site * alpha, per_cycle=[move(1, site, occupied), spend(1, alpha)],
                 publish_extent=True)
    release = cycle(rate=off * occupied, per_cycle=[move(1, occupied, site), form(1, alpha)])


beta_site, gamma_site, beta_bound, gamma_bound = states = tuple(
    cell.stock(cytosol, "surface_cdh11_p120_" + label, U)
    for label in ("ctnnb1", "jup", "ctnnb1_ctnna1", "jup_ctnna1")
)
parts: tuple[Component, ...] = (
    CdhElevenDock(site=beta_site, alpha=single, occupied=beta_bound).named("cdh11_beta_docking"),
    CdhElevenDock(site=gamma_site, alpha=single, occupied=gamma_bound).named("cdh11_gamma_docking"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
