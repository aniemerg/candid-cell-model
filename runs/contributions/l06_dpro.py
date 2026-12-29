"""At matched PAT1 input compare EPRS1 substrate and catalase use
as peroxisomal DAO varies. Keep nitrogen in the ring. One complete
D-to-L passage consumes O2 and NADPH and produces H2O2 and NADP+.
The FAD prosthetic group returns to DAO on each complete turnover.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_crym import pyr2c
from runs.contributions import l08_dao as dao
from runs.contributions.l08_pat1_beta import dpro
from runs.contributions.l08_pxmp2_ketone import KetonePore, pore
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class ProlineOxidation(Component):
    source = (
        "MAR00442 plus reoxidation. UniProt P14920 human DAO D-proline "
        "Km 1.7 mM at assumed 1 mM/U. Borrow l08_dao 1/(U T) oxygen "
        "slope and allocate the fraction outside D-alanine occupancy. "
        "Assume reversible PXMP2 access for both small solutes using "
        "the acetoacetate 0.25/(U T) permeability and equal volumes."
    )
    enzyme: Stock = reads_amount(U)
    competing: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    half = parameter(1.7 * U, within=(0.001, 1000))
    _free = enzyme * dao.parts[0].half / (dao.parts[0].half + competing)
    convert = cycle(rate=dao.parts[0].activity * _free * oxygen * substrate / (half + substrate),
                    per_cycle=[move(1, substrate, product), move(1, oxygen, peroxide)],
                    publish_extent=True)


local = cell.stock(dao.peroxisome, "d_proline", U)
imine = cell.stock(dao.peroxisome, "pyrroline_2_carboxylate", U)
parts: tuple[Component, ...] = (
    KetonePore(channel=pore, local=local, cyt=dpro).named("pxmp2_d_proline"),
    ProlineOxidation(enzyme=dao.active, competing=dao.local, substrate=local, product=imine,
                     oxygen=dao.oxygen, peroxide=dao.peroxide).named("dpro_prolineoxidation"),
    KetonePore(channel=pore, local=imine, cyt=pyr2c).named("pxmp2_pyr2c"),
    Access(pool=local).named("peroxisomal_d_proline_access"),
    Access(pool=pyr2c).named("cytosolic_pyr2c_access"),
)
start: dict[Stock, Quantity] = {local: 0 * U, imine: 0 * U}
