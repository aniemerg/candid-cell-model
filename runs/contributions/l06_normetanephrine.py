"""MAR06750 P21964. Compare MAOA reduction and SULT1A4 product
at matched NET influx across SAM supply. Count one catecholamine
and one transferred methyl per normetanephrine formed. Only free
cytosolic noradrenaline is eligible. No granule access.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_comt import MembraneCOMT, enzyme, sam, sah
from runs.contributions.l08_net import internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NoradrenalineMethylation(MembraneCOMT):
    source = (
        "Human-GEM MAR06750. Choose cytosol-facing COMT. Borrow "
        "human brain membrane dopamine and SAM Km 3.3 and 3.1 µM "
        "(PMID 7082642), 3.1 µM/U and 1/T saturation. Noradrenaline "
        "affinity assumed equal, with negligible dopamine and DOPAC "
        "occupancy in this comparison. Buffer Mg and H+."
    )


product = cell.stock(cytosol, "normetanephrine", U)
parts: tuple[Component, ...] = (
    NoradrenalineMethylation(enzyme=enzyme, dopamine=internal, product=product, donor=sam, spent=sah),
)
start: dict[Stock, Quantity] = {product: 0 * U}
