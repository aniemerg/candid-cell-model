"""R-HSA-6781764. doi:10.1038/ncb2346 supports R-SMAD
monoubiquitin removal. Select the SMAD1 and SMAD2 alternatives
in cytosol. Release one Ub per singly modified substrate, not
three per protein from the grouped event. Assume accessible post-
activation cohorts with two retained receptor phosphates each.
Compare SMAD4 partition and TIFAB occupancy. Count tagged, held
and cleaved in each R-SMAD total. Only held and cleaved reserve
USP15. Keep the tagged cohort outside promoter recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_smad import smad1_p
from runs.contributions.l09_tifab import usp15
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l10_tgfbr1 import dual
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RSmadContact(InhibitorBinding):
    source = (
        "Assume reversible USP15 association on the TIFAB contact "
        "scale 1/(U T), off 0.5/T. One client at a time."
    )


class RSmadReturn(Component):
    source = (
        "Preserve enzyme association immediately after hydrolysis "
        "as in the event product. Assume 1/T hydrolysis and release "
        "as for USP21, water buffered."
    )
    occupied: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    trim = cycle(rate=activity * occupied, per_cycle=[move(1, occupied, cleaved), form(1, ub)])
    release = cycle(rate=off * cleaved,
                    per_cycle=[move(1, cleaved, restored), form(1, enzyme)], publish_extent=True)


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for name, restored in (("smad1", smad1_p), ("smad2", dual)):
    tagged, held, cleaved = tuple(cell.stock(cytosol, prefix + name, U) for prefix in (
        "monoub_activated_", "usp15_monoub_", "usp15_cleaved_",
    ))
    parts += (
        RSmadContact(inhibitor=usp15, partner=tagged, bound=held).named("usp15_bind_" + name),
        RSmadReturn(occupied=held, cleaved=cleaved, enzyme=usp15, restored=restored,
                    ub=ubiquitin).named("usp15_release_" + name),
        Access(pool=held).named("usp15_bound_access_" + name),
    )
    start.update({s: 0 * U for s in (tagged, held, cleaved)})
