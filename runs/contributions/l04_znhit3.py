"""PMID 27594683 resolves the human ZNHIT3:NUFIP1 contact.
PMID 25404746 places ZNHIT3 in a protein-only pre-snoRNP and
supports loss on RNA association. Resolve one ZNHIT3 on the
existing NUFIP1:SNU13:NOP58 unit. Assume association can occur
after NOP58 loading and buffered BCD1 and RUVBL partners.
No receptor activity inferred.

Compare U3 supply at fixed ZNHIT3 for free ZNHIT3 and NUFIP1
available for another SNU13 commitment. Count both free and
occupied ZNHIT3. Count the occupied stage in NOP58 and SNU13
balances through FBL incorporation and subsequent NOP56 loading.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_nufip1 as u3
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class U3Exchange(Component):
    source = "Match 1 T unit capture with or without ZNHIT3. No assumed catalytic enhancement."
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    fbl: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=capture * held * rna * fbl,
                     per_cycle=[move(1, held, loaded), spend(1, rna), spend(1, fbl), form(1, factor)],
                     publish_extent=True)


free = cell.stock(nucleus, "free_znhit3", U)
held = cell.stock(nucleus, "znhit3_nufip1_snu13_nop58", U)
parts: tuple[Component, ...] = (
    # Borrow NUFIP1 1 T unit encounter and assume 2 T residence.
    CapPartner(cap=u3.module, partner=free, occupied=held,
               association=1 / (U * T)).named("znhit3_nufip1_binding"),
    Access(pool=u3.module).named("nufip1_module_access"),
    Access(pool=u3.rna).named("u3_snu13_input_access"),
    Access(pool=held).named("znhit3_release_access"),
    U3Exchange(factor=free, held=held, rna=u3.rna, fbl=u3.active, loaded=u3.loaded),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=free).named("bl_l04_znhit3_free_access"),
)
