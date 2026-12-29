"""R-HSA-450394, PMID 15014438. Resolve the RNA-bound fraction of
diphosphorylated TTP that retains 14-3-3 beta. Assume no message
exchange during occupancy. Borrow BRF1 association at 1/T with unit
YWHAB and mean residence 2 T. This is a closed pulse. Count a single
binding unit of YWHAB, one TTP, two phosphates and one FOS in held.

Compare matched phospho-BRF1 with and without an incoming phospho-TTP
cohort. Available YWHAB, DCP1A recruitment by BRF1 and FOS return can
all change even when phospho-TTP itself cannot recruit deadenylase.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_brf1_ywhab as adapter, l04_ttp_mk2 as ttp
from runs.contributions.l05_cap import CapAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


held = cell.stock(cytosol, "ywhab_ps60_ps186_zfp36_fos", U)
parts: tuple[Component, ...] = (
    CapAccess(cap=ttp.protected).named("pttp_fos_access"),
    adapter.AdaptorProtection(available=adapter.ywhab, substrate=ttp.protected,
                              protected=held).named("pttp_ywhab"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
