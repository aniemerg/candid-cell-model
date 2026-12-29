"""Basal keratinocyte pulse. Start without preloaded mobile IF-plectin,
other IF inputs or spare keratin contacts. Supply free plectin, set
basal_fraction to one and vary K14 at fixed K5. Follow alpha6beta4
anchorage. Count each incorporated K5/K14 tetramer once in packed.
An occupied site remains attached through mobile, LINC, actin and
plaque states, becoming l01_plec.vacant upon mitotic release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_gfap_plec import linker
from runs.contributions.l12_linc import mobile
from runs.contributions.l12_ppl import accessible


class BasalPlectin(Component):
    source = (
        "PMID 24940650, plectin C-terminal binding stronger to K5/K14 "
        "filaments than intermediates in vitro. Use only incorporated "
        "contacts from l04_tp63. Basal fraction selects the pure basal "
        "scenario because sites pool keratin identities. Borrow vimentin "
        "capture 1/(U T), with one beta4-competent plectin per site "
        "and negligible spontaneous detachment in the short pulse."
    )
    sites: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    basal_fraction = parameter(0, within=(0, 1))
    capture = parameter(1 / (U * T), nonnegative=True)
    couple = cycle(rate=basal_fraction * capture * sites * free,
                   per_cycle=[move(1, free, linked), spend(1, sites)], publish_extent=True)


route = BasalPlectin(sites=accessible, free=linker, linked=mobile)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
