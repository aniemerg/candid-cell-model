"""Human-GEM MAR12191. PMC5925157 Fig 4 distinguishes DCA-3G and
DCA-24G in human liver and kidney microsomes. Select UGT2B7 for
the 3-O ether from the model alternatives as in CDCA-3G. This
isoform assignment remains provisional since the microsomal
measurement does not isolate UGT2B7. Assume rapid ER access.

At equal free DCA input vary the UGT2B7 to UGT2A1 ratio and compare
DCA regioisomers and competition with CDCA and HDCA. Sum free,
two enzyme-bound states and two retained conjugates for DCA. Count
one luminal UDP-GlcA converted to UDP per product. Buffer protons.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdca3 import active, lumen, udp
from runs.contributions.l05_dca24 import DcaCapture, dca
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DcaEther(DcaCapture):
    source = (
        "Match DCA-24G 1 U acid and donor scales, 1/T release and "
        "1/T transfer at saturation. Use an equal-kinetics reference "
        "to resolve competition without inferring tissue activity."
    )


held = cell.stock(cytosol, "er_ugt2b7_dca", U)
product = cell.stock(cytosol, "er_dca_3_glucuronide", U)
parts: tuple[Component, ...] = (
    DcaEther(held=held, product=product, ugt=active, cdca=dca, lumen=lumen, udp=udp, half=1 * U),
    Access(pool=dca).named("cytosolic_dca_access"),
    Access(pool=held).named("ugt2b7_dca_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, product: 0 * U}
