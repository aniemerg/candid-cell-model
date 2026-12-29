"""R-HSA-4341072. Vary SUMO2 charging at fixed all-trans-retinoate.
A tagged preassembled receptor waits for SENP6 before RARB2 capture.
Count one receptor pair and one SUMO2 per held unit. UBC9 returns
on transfer. RXRA modification at occupied sites remains distinct.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_rxra import receptor
from runs.contributions.l09_arf import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a3 import acid
from runs.contributions.l10_rxra import senp6
from runs.contributions.l10_sumo2 import charged, mature
from runs.nuclear_inventory import cell, nucleus


class RaraAvailability(Component):
    source = (
        "PMID 19850744 supports ligand-associated RARA modification "
        "at K166/K171 and implicates SENP6. Assume one of these marks "
        "per pair and unavailable receptor during redistribution, "
        "without specifying export or direct DNA affinity. Count held "
        "pairs with nuclear cohort. No specific E3 assigned. Borrow "
        "l10_aldh1a3 ligand midpoint and l10_rxra transfer/edit scales."
    )
    pair: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    tag: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    editing = parameter(0.5 / (U * T), nonnegative=True)
    pause = cycle(rate=transfer * pair * donor * ligand / (ligand + 0.1 * U),
                  per_cycle=[move(1, pair, held), move(1, donor, discharged)], publish_extent=True)
    restore = cycle(rate=editing * editor * held,
                    per_cycle=[move(1, held, pair), form(1, tag)], publish_extent=True)


held = cell.stock(nucleus, "sumo2_rara_rxra_redistributing", U)
route = RaraAvailability(pair=receptor, ligand=acid, donor=charged, discharged=free,
                         held=held, editor=senp6, tag=mature)
parts: tuple[Component, ...] = (route, Access(pool=receptor).named("rar_rxr_pair_access"))
start: dict[Stock, Quantity] = {held: 0 * U}
