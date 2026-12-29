"""Resolve a TTBK2-primed CEP83 subcohort before membrane docking.

Compare early peripheral IFT-A loading with CEP83 phosphorylation on
or off at matched TTBK2, preserving the existing MPP9 reaction. Track
primed sites in the appendage total and four phosphates per priming
event, retained implicitly on the merged docked cohort. Transfer Rabin8
and return targeting Rab11A only for the loaded-vesicle route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l08_rabin8 import gef
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_cep83 import assembled, vesicles, docked
from runs.contributions.l11_cep164 import loaded
from runs.contributions.l12_cp110 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AppendagePriming(Component):
    source = (
        "Q6IQ55 and PMID 31455668: four TTBK2-dependent CEP83 sites, "
        "phosphorylation promotes vesicle docking. Assume rapid local "
        "kinase recruitment to CEP164-competent assemblies and a lumped "
        "four-transfer branch with one limiting encounter, matching "
        "MPP9 at unit partners. Assume twofold capture over basal for "
        "either carrier, buffered protons and stable marks during docking."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    targeting: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    sites = share(primed, capacity=ceiling * primed, grant=proportional)
    carriers = share(loaded, capacity=ceiling * loaded, grant=proportional)
    prime = cycle(rate=activity * enzyme * site * atp,
                  per_cycle=[move(1, site, primed), move(4, atp, adp)], publish_extent=True)
    dock = cycle(rate=capture * primed * plain,
                 per_cycle=[move(1, primed, attached), spend(1, plain)], publish_extent=True)
    deliver = cycle(
        rate=capture * primed * loaded,
        per_cycle=[move(1, primed, attached), spend(1, loaded), form(1, targeting), form(1, delivered)],
        publish_extent=True,
    )


primed = cell.stock(cytosol, "ttbk2_primed_cep83_appendage", U)
route = AppendagePriming(
    enzyme=kinase, site=assembled, primed=primed, plain=vesicles, loaded=loaded,
    attached=docked, targeting=rab, delivered=gef, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {primed: 0 * U}
