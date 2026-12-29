"""Q9Y3M2, PMID 18573912. Akt phosphorylation of Chibby
Ser20 supports 14-3-3 recognition. Use active AKT1 to prepare
the nuclear scaffold for the shared YWHAZ/CTNNB1 export route.
Replace a matched phospho-CBY1 pulse with unmodified protein.
Exclude the distinct ciliary pool. No dephosphorylation assumed
over the short pulse. Compare XPO1 occupancy and CTNNB1 arrival
at varying available kinase. Count one phosphate from ATP on
each prepared CBY1, including nuclear trimers, arrived and held
cargo, with no further ATP cost on scaffold reuse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_sox2_akt import MitfKinase, active, atp_c, adp_c
from runs.contributions.l08_cby1 import cby
from runs.nuclear_inventory import cell, nucleus


class ChibbyActivation(MitfKinase):
    source = "Borrow SOX2 rapid nuclear AKT1 and ATP access and 1/(U² T) transfer."


plain = cell.stock(nucleus, "unmodified_nuclear_cby1", U)
parts: tuple[Component, ...] = (
    ChibbyActivation(enzyme=active, before=plain, after=cby, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {plain: 0 * U}
