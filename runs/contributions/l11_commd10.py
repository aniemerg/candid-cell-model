"""At fixed USP8 and NEDD4L vary free COMMD10 with remaining ring
partners supplied and no preassembled Commander. Follow sodium uptake
and Notch return. Count one alpha-beta-gamma channel in each state
and one detached ubiquitin package per rescue before any recharging.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_commander import localized
from runs.contributions.l11_sgk3 import internal, channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ChannelReturn(Component):
    source = (
        "Q9Y6G5 PMID 29997525 COMMD10 interaction with ENaC and "
        "effects on surface abundance in FRT epithelia. PMID 23297398 "
        "USP8-dependent protection of endosomal ENaC. Hypothesize "
        "sequential USP8 clearance and recycling via a COMMD10-containing "
        "Commander rather than assigning COMMD10 a catalytic role. "
        "Select salvageable channels only. Match NEDD4L unit transfer "
        "scale and l11_commd9 unit sorting and 1 T return. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    sorter: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    rescue = cycle(rate=activity * enzyme * tagged,
                   per_cycle=[move(1, tagged, cleared), form(1, package)], publish_extent=True)
    load = cycle(rate=capture * sorter * cleared, per_cycle=[move(1, cleared, held), spend(1, sorter)])
    deliver = cycle(rate=transit * held, per_cycle=[move(1, held, surface), form(1, sorter)], publish_extent=True)


enzyme, cleared, package, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "endosomal_active_usp8", "cleared_internal_enac_abg", "enac_detached_ubiquitin_packages",
    "commander_enac_abg",
))
parts: tuple[Component, ...] = (
    ChannelReturn(enzyme=enzyme, tagged=internal, cleared=cleared, package=package,
                  sorter=localized, held=held, surface=channel),
    synthesis(enzyme, 0 * U / T, source="Optional endosomal USP8 pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow SGK3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
