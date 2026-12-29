"""P51116. PMID 26109663 mouse hippocampal Dlg4 translation and
cooperative 3' UTR binding. Extrapolate to a human neuronal pulse.
Assume FMRP freed during the CYFIP1 switch can join FXR2 on the
message. Effective co-occupancy, no stable free heterodimer assumed.
Assume rapid movement of new unacylated scaffold into the same
accessible pool as depalmitoylated DLG4 before ZDHHC15 use.

Vary FXR2 at matched Rac activity and template supply. Follow
palmitoyl-CoA use and GluN2B retention. Count one template and
one of each factor in occupied. Both initiation modes draw on
the same free ribosomes and each returns one upon completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_cyfip1 import released
from runs.contributions.l11_abhd17b import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CooperativeBinding(Component):
    source = (
        "Assume unit FMRP and FXR2 give a 1 T capture delay. Borrow "
        "2 T cap partner residence. Both templates stable over this pulse."
    )
    fxr2: Stock = reads_amount(U)
    fmrp: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * fxr2 * fmrp * message,
                    per_cycle=[move(1, message, occupied), spend(1, fxr2), spend(1, fmrp)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, message), form(1, fxr2), form(1, fmrp)])


fxr2, message, occupied, basal, assisted = (
    cell.stock(cytosol, name, U) for name in (
        "free_fxr2", "dlg4_mrna", "dlg4_fmrp_fxr2", "dlg4_basal_80s", "dlg4_assisted_80s",
    )
)
parts: tuple[Component, ...] = (
    CooperativeBinding(fxr2=fxr2, fmrp=released, message=message, occupied=occupied),
    # Assume twofold activation relative to half the standard loading rate.
    tr.Translation(message=message, free=tr.free, engaged=basal, product=free,
                   loading=0.5 / (U * T)).named("dlg4_basal"),
    tr.Translation(message=occupied, free=tr.free, engaged=assisted, product=free
                   ).named("dlg4_assisted"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (fxr2, message, occupied, basal, assisted)}
