"""Q5BJF6-3, PMID 17646400. Use the cenexin 3 interaction
with Rab8A in a ciliated epithelial pulse. Distinguish this ciliary
cohort from centriolar MARK4-recruiting sites in l12_cp110. Assume
access to GTP-bound Rab8A after Rabin8 exchange, without inferring
absolute nucleotide selectivity. Site occupancy represents residence
away from the preciliary pool, without assigning cargo to ODF2.

Compare early PKD2 delivery and JFC1 capture across cenexin inputs.
Each occupied site holds one Rab8A and its GTP until release. Sum the
free and occupied cohort for cenexin, and include occupied when counting
total Rab and bound guanine nucleotide. No hydrolysis upon dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_rabin8 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CiliaryRetention(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    # Match JFC1 capture and release scales, including rapid transit
    # to and from the ciliary membrane in the effective encounter.
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * active * sites, per_cycle=[move(1, active, retained), spend(1, sites)],
                    publish_extent=True)
    return_rab = cycle(rate=release * retained, per_cycle=[move(1, retained, active), form(1, sites)])


sites = cell.stock(cytosol, "ciliary_cenexin3_sites", U)
retained = cell.stock(cytosol, "ciliary_cenexin3_rab8a_gtp", U)
parts: tuple[Component, ...] = (CiliaryRetention(sites=sites, active=active, retained=retained).named("cenexin3_ciliaryretention"),)
start: dict[Stock, Quantity] = {sites: 0 * U, retained: 0 * U}
