"""Human-GEM MAR12276. Follow lithocholate and the full product
name, resolving the ambiguous CDCA-3G abbreviation as LCA-3G here.
PMC3815633 supports recombinant human UGT2A1 3-O glucuronidation.
GBA2 releases free LCA from its glucoside. Both that substrate and
the resulting glucuronide retain a sugar-derived group of distinct
oxidation state. No direct glucuronide hydrolysis by GBA2 assumed.

At equal GBA2 supply compare lithocholoyl-CoA delivery to BAAT and
HCA-24G production as SLC35D1 availability varies. Each LCA retained
in the ER enzyme complex counts once towards LCA and UGT2A1. One
luminal UDP-GlcA becomes UDP per transfer. Buffer protons.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dca24 import DcaCapture, active, lumen, udp
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gba2 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LcaEther(DcaCapture):
    source = (
        "Assume rapid access to ER and DCA-like apparent midpoint 1 U "
        "for LCA and UDP-GlcA. Use 1/T escape and 1/T saturated transfer "
        "for a single accessible 3-O track."
    )


held = cell.stock(cytosol, "er_ugt2a1_lca", U)
product = cell.stock(cytosol, "er_lca_3_glucuronide", U)
parts: tuple[Component, ...] = (
    LcaEther(held=held, product=product, ugt=active, cdca=acid, lumen=lumen, udp=udp, half=1 * U),
    Access(pool=acid).named("cytosolic_lithocholate_access"),
    Access(pool=held).named("ugt2a1_lca_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, product: 0 * U}
