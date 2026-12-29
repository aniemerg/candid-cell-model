"""PMID 36161484, human cell fractionation and complementation support
a noncatalytic role for NOP2 in box C/D snoRNP stability and recovery
of U3 and FBL. No binary FBL interaction assumed. Represent protection
as reversible association with assembled U3. While associated the
guide can meet NOL11-primed sets but cannot disassemble. Assume release
of NOP2 on 47S capture. No methyl donor needed for stabilization.

Use l06_nol11 unit loading and capture rates and a 4 T residence
matching basal U3 lifetime. Vary NOP56 at fixed NOP2 and track
competing 28S methylation. Count protected particles once each
in NOP2, NOP56 and FBL inventories."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l04_nop2 import active
from runs.contributions.l06_nol11 import u3, primed, pre_rrna, captured
from runs.contributions.l09_turnover import Access


class U3Residence(Component):
    source = __doc__
    protected: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    nop2: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    protect = cycle(rate=bind * guide * nop2,
                    per_cycle=[move(1, guide, protected), spend(1, nop2)])
    detach = cycle(rate=release * protected,
                   per_cycle=[move(1, protected, guide), form(1, nop2)])
    load = cycle(
        rate=encounter * protected * primed * precursor,
        per_cycle=[move(1, primed, captured), spend(1, precursor),
                   spend(1, protected), form(1, nop2)], publish_extent=True,
    )


protected = cell.stock(nucleus, "nop2_nop56_fbl_u3", U)
reaction = U3Residence(
    protected=protected,
    guide=u3,
    nop2=active,
    primed=primed,
    precursor=pre_rrna,
    captured=captured,
)
parts: tuple[Component, ...] = (reaction, Access(pool=protected).named("protected_u3_access"),
    Access(pool=primed).named("nol11_guide_choice"),)
start: dict[Stock, Quantity] = {
    protected: 0 * U,
}
