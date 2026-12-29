"""Haptoglobin captures intact extracellular ferric hemoglobin dimers.

Compare free hemopexin and lysosomal delivery through LRP1. Count
two protected hemes, two globin chains and one haptoglobin binding
site per complex. Binding competes with the first beta heme loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_methemoglobin import fast as dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlasmaCapture(Component):
    source = (
        "Reactome R-HSA-2168885 PMID 22922649 Hb-Hp structure and "
        "PMID 24486321 human Hp prevents detectable heme loss from "
        "ferric Hb. Use binding-site units across Hp oligomers. "
        "Neglect dissociation during plasma pulse and assume twice "
        "the fast beta loss hazard at 1 U sites. Allow 3 pools/T "
        "for capture plus exchange."
    )
    hemoglobin: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    allocation = share(hemoglobin, capacity=limit * hemoglobin, grant=proportional)
    association = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=association * hemoglobin * sites,
                 per_cycle=[move(1, hemoglobin, complexed), spend(1, sites)], publish_extent=True)


sites = cell.stock(cytosol, "external_haptoglobin_sites", U)
bound = cell.stock(cytosol, "external_haptoglobin_methb_dimer", U)
parts: tuple[Component, ...] = (PlasmaCapture(hemoglobin=dimer, sites=sites, complexed=bound),)
start: dict[Stock, Quantity] = {sites: 0 * U, bound: 0 * U}
