"""R-HSA-975902. Human ST6GAL1 doi:10.1038/s41467-022-34029-7.
Use only the oxidized enzyme from l02_qsox1. Compare alpha2,6 and
alpha2,3 termination at equal active enzyme input, then vary QSOX1
with the same reduced ST6GAL1 supply. Both cap the same terminal Gal,
using one CMP-Neu5Ac and returning one CMP.

Arm preferences reported for biantennary glycans (JBC article
S0021925820554628) cannot be assigned after terminal sites pool.
Use an effective accessible site rate. Keep separate from the
secreted glycopeptide reporter and count caps in the site balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_qsox1 import active
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l12_lactose import GalTransfer, modified


class Alpha26Antenna(GalTransfer):
    source = (
        "R-HSA-975902. Borrow 1/(U² T) from l02_qsox1 for low "
        "combined acceptor load, matching ST3GAL4. Protons buffered."
    )


capped = golgi_stock("n_antenna_26_sialyl_lacnac")
route = Alpha26Antenna(active=active, donor=donor, acceptor=modified, product=capped, released=cmp)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {capped: 0 * U}
