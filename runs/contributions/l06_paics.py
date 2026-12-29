"""Human-GEM 2.2.0 MAR04804 (CC BY 4.0). At limiting aspartate
compare AIR recovery and AICAR arrival with reverse flux disabled.
Each decarboxylation releases one occupied PAICS site, one AIR
and one CO2. ATP is used only by the existing ligation reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_paics import vacant, loaded, air, gas


class CairReturn(Component):
    source = (
        "P22234, Biochemistry 61 (2022) 575 human PAICS. Bulk CAIR "
        "can undergo decarboxylation and recarboxylation. Here assume "
        "only a small fraction of bound CAIR samples the reverse "
        "reaction before channeling. Use 0.1/T, one tenth the assumed "
        "maximal ligation rate. No equilibrium constant inferred. "
        "Buffer protons and reuse the loaded catalyst itself."
    )
    occupied: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    ribotide: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    reverse = parameter(0.1 / T, nonnegative=True)
    release = cycle(rate=reverse * occupied,
                    per_cycle=[move(1, occupied, available), form(1, ribotide), form(1, carbon)],
                    publish_extent=True)


route = CairReturn(occupied=loaded, available=vacant, ribotide=air, carbon=gas)
parts: tuple[Component, ...] = (route, Access(pool=loaded).named("paics_bound_cair_access"))
start: dict[Stock, Quantity] = {}
