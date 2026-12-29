"""R-HSA-8952044. PMC3786212, isolated PONY domains promote
Ac-UBE2F transfer to CUL5 CTD with RBX2. Select cytosolic DCUN1D2.
Assume the shared UBE2F cohort is N-acetylated throughout. Keep
the existing basal transfer on unbound E2. Include held donor in
UBE2F, cofactor and activated NEDD8 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_dcun1d2 import factor, DonorPositioning
from runs.contributions.l09_ube2f import free, loaded, nascent, active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PositionUBE2F(DonorPositioning):
    source = (
        "PMID 23201271 DCNL2 PONY affinity for acetylated UBE2F about "
        "5 micromolar. Assume 10 micromolar/U locally so borrowed 1/(U T) "
        "capture and 0.5/T dissociation give 0.5 U Kd also for loaded E2."
    )


class AssistedCul5(Component):
    source = "Borrow DCUN1D2 fourfold acceleration over basal per site, one NEDD8 per CUL5."
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transfer = parameter(4 / (U * T), nonnegative=True)
    activate = cycle(rate=transfer * held * core,
                     per_cycle=[move(1, core, ready), spend(1, held), form(1, idle), form(1, released)],
                     publish_extent=True)


bound = cell.stock(cytosol, "dcun1d2_ac_ube2f_nedd8", U)
parts: tuple[Component, ...] = (
    PositionUBE2F(inhibitor=factor, partner=loaded, bound=bound),
    AssistedCul5(held=bound, released=factor, idle=free, core=nascent, ready=active),
    Access(pool=bound).named("dcun1d2_ube2f_access"),
    Access(pool=loaded).named("loaded_ube2f_access"),
    Access(pool=nascent).named("nascent_cul5_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
