"""Golgi Rabin8 can arrive on the vesicle that initiates basal docking.

Track a Golgi-derived subset of preciliary vesicles. Binding sequesters
TGN GEF from opsin sorting, then docking transfers it to basal Rab8
exchange and BBSome capture. Count loaded in vesicle and Rabin8 totals,
also in RAB11A-GTP totals. Include basal delivery when accounting for TGN depletion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_asap1_fip3 import gef as tgn, rab
from runs.contributions.l08_rabin8 import gef as basal
from runs.contributions.l11_cep83 import assembled, vesicles, docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CiliaryVesicle(Component):
    source = (
        "Reactome R-HSA-5638009, PMID 23253480 Cep164 interaction with "
        "Rabin8 and vesicle docking. Assume assembled sites are CEP164 "
        "competent as in l12_c2cd3. One GEF per carrier, retained at the "
        "base after docking. Reuse l01_asap1_fip3 TGN allocation and "
        "1 T loading and residence at unit inputs. Match l11_cep83 "
        "unladen docking hazard, allow both demands at unit partners."
    )
    # R-HSA-5638014, PMID 20308558 Rabin8 as a direct Rab11 effector.
    # One targeting Rab11A-GTP per loaded vesicle. Assume rapid return
    # after docking with buffered nucleotide as in rod sorting.
    targeting: Stock = reads_amount(U)
    origin: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    targeting_access = share(targeting, capacity=ceiling * targeting, grant=proportional)
    carriers = share(mobile, capacity=ceiling * mobile, grant=proportional)
    sites = share(site, capacity=ceiling * site, grant=proportional)
    recruit = cycle(rate=binding * origin * mobile * targeting,
                    per_cycle=[move(1, mobile, loaded), spend(1, origin), spend(1, targeting)])
    leave = cycle(rate=release * loaded,
                  per_cycle=[move(1, loaded, mobile), form(1, origin), form(1, targeting)])
    dock = cycle(rate=capture * site * loaded,
                 per_cycle=[move(1, site, attached), spend(1, loaded), form(1, delivered), form(1, targeting)],
                 publish_extent=True)


loaded = cell.stock(cytosol, "preciliary_vesicle_rab3ip", U)
route = CiliaryVesicle(targeting=rab, origin=tgn, mobile=vesicles, loaded=loaded,
                       site=assembled, attached=docked, delivered=basal)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {loaded: 0 * U}
