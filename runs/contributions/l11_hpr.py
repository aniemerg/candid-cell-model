"""Human plasma HPR competes with haptoglobin for unoccupied Hb.

At equal free dimers and Hp, follow Hp-Hb complex formation and
heme exchange with hemopexin. Count two globins and two hemes per
occupied HPR site. Keep these complexes outside CD163 uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l11_methemoglobin import fast as dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RelatedProteinCapture(Component):
    source = (
        "Reactome R-HSA-2168889 PMID 16778136 and PMID 36129375 "
        "human plasma binding and CD163 discrimination. Assume binding "
        "of ferric dimers at the Hp association scale 2/(U T) with "
        "one available site per dimer. Treat occupied HPR as stable "
        "over the short comparison. Reuse Hp dimer allocation."
    )
    hemoglobin: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=association * hemoglobin * sites,
                 per_cycle=[move(1, hemoglobin, complexed), spend(1, sites)], publish_extent=True)


sites = cell.stock(cytosol, "external_hpr_sites", U)
bound = cell.stock(cytosol, "external_hpr_methb_dimer", U)
parts: tuple[Component, ...] = (RelatedProteinCapture(hemoglobin=dimer, sites=sites, complexed=bound),)
start: dict[Stock, Quantity] = {sites: 0 * U, bound: 0 * U}
