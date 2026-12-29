"""R-HSA-1981157. Share finite donor-loaded LH3 across I, IV, VI, X.

PMID 1009926 chick embryo enzyme kinetics support ordered Mn,
UDP-glucose then collagen association and release of glycosylated
chain before UDP. Transfer this order to O60568 with Mn retained.
The four chain modules now move loaded to spent per Gal-Hyl site,
leaving only a single donor-binding and UDP-release process.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_plod3 import active
from runs.contributions.l02_uggt2 import donor, udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LH3NucleotideExchange(Component):
    source = (
        "Use 1 T donor capture at unit inputs and matched dissociation "
        "to put half the enzyme in loaded form before acceptor entry. "
        "Use 1/(U T) transfer per chain cohort to retain initial 0.5/T "
        "hazard there. Release UDP in 0.5 T. Share loaded across all "
        "acceptors. Assume occupied units unavailable to hydroxylation "
        "and retirement during this interval, a scheduling approximation "
        "rather than cross-domain inhibition. No product rebinding."
    )
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    free_access = share(free, capacity=limit * free, grant=proportional)
    loaded_access = share(loaded, capacity=limit * loaded, grant=proportional)
    bind = cycle(rate=capture * free * donor,
                 per_cycle=[move(1, free, loaded), spend(1, donor)])
    detach = cycle(rate=off * loaded,
                   per_cycle=[move(1, loaded, free), form(1, donor)])
    unload = cycle(rate=release * spent,
                   per_cycle=[move(1, spent, free), form(1, udp)], publish_extent=True)


loaded = cell.stock(cytosol, "er_lh3_udp_glucose", U)
spent = cell.stock(cytosol, "er_lh3_udp", U)
route = LH3NucleotideExchange(free=active, loaded=loaded, spent=spent, donor=donor, udp=udp)
parts: tuple[Component, ...] = (route,)
# At fixed UDP-Glc and VI input vary type X Gal-Hyl and compare VI
# tetramer arrival. LH3 includes free, loaded, spent and all client complexes. Include loaded in
# glucose balance and count client-bound sugar and nucleotide. Transfer
# extents sum to net increase of spent and UDP-bound products plus UDP release extent.
start: dict[Stock, Quantity] = {loaded: 0 * U, spent: 0 * U}
