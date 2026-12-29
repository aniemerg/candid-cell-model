"""Human-GEM MAR12246. PMC3815633 reports C24 glucuronidation
of hyocholic acid by recombinant human UGT2A1. Select that enzyme
in an ER cohort with UGT2B7 6-O transfer. Use the donor delivered
by SLC35D1 and the HCA pool already accessible in the ER. Distinct
from hyodeoxycholate and its products.

At matched HCA and UGT2A1 delivery vary deoxycholate and compare
HCA diversion to the 6-O product. Count one HCA per bound site
and either conjugate, and free plus DCA-bound plus HCA-bound sites
for enzyme turnover. Each product releases one UDP to ENTPD5.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dca24 import DcaCapture, active, lumen, udp
from runs.contributions.l05_hca6 import hca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HcaEster(DcaCapture):
    source = (
        "Use matched HCA-6G and HCA-24G midpoints of 1 U each "
        "for acid and donor. Assume DCA-like 1/T release and 1/T "
        "transfer at saturation, independent of the tissue of origin."
    )


held = cell.stock(cytosol, "er_ugt2a1_hca", U)
product = cell.stock(cytosol, "er_hyocholate_24_glucuronide", U)
parts: tuple[Component, ...] = (
    HcaEster(held=held, product=product, ugt=active, cdca=hca, lumen=lumen, udp=udp, half=1 * U),
    Access(pool=hca).named("er_hyocholate_access"),
    Access(pool=held).named("ugt2a1_hca_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, product: 0 * U}
