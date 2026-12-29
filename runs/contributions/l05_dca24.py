"""Human-GEM MAR12187. Use UGT2A1 from l06_hdca for DCA-24G
as supported by recombinant human enzyme in PMC3815633. Use an
accessible intracellular deoxycholate pulse after uptake. Exclude
external sensory ligand, and distinguish DCA from its HDCA isomer.
Use rapid presentation to ER and retain the ester there.

At fixed hyodeoxycholate compare HDCA-6G and HDCA-24G formation
across DCA supply. Bound enzyme is protected from turnover and
unavailable for either HDCA transfer. Count one DCA and UGT2A1 per
bound complex and one UDP released per conjugate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_cdca24 import BileAcidGlucuronidation
from runs.contributions.l06_hdca import active, lumen, udp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DcaCapture(BileAcidGlucuronidation):
    source = (
        "Assume the HDCA unit acid scale at saturated donor and 1/T "
        "turnover for comparison. Borrow CDCA 1/T release and 1 U "
        "donor midpoint. No extrapolation of microsomal Vmax to T."
    )


dca = cell.stock(cytosol, "deoxycholate", U)
held = cell.stock(cytosol, "er_ugt2a1_dca", U)
product = cell.stock(cytosol, "er_dca_24_glucuronide", U)
parts: tuple[Component, ...] = (
    DcaCapture(held=held, product=product, ugt=active, cdca=dca, lumen=lumen, udp=udp, half=1 * U),
    Access(pool=active).named("free_ugt2a1_access"),
    Access(pool=held).named("ugt2a1_dca_access"),
)
start: dict[Stock, Quantity] = {dca: 0 * U, held: 0 * U, product: 0 * U}
