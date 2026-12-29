"""Finite cytoplasmic microtubule sites for the existing KRIT1 cohort.

O00522 GO:0008017 IDA 17223. PMC2580780, in vitro microtubule
co-sedimentation: ICAP1 suppresses KRIT1 binding. Approximate this by
excluding ICAP1-bound KRIT1 from capture. Neither ICAP1 consumption by
the lattice nor simultaneous junction residence is assumed. No ciliary
or mitotic track is reassigned to this cytoplasmic cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l12_krit1 import krit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatticeRetention(Component):
    source = (
        "PMID 21633110 links Rap1 binding to KRIT1 release. Lump basal "
        "release and unresolved Rap1 state into a first-order return. "
        "Borrow the ICAP1 model encounter scale and assume intermediate "
        "residence (2 T) between ICAP1 and CCM2 capture contexts."
    )
    mobile: Stock = reads_amount(U)
    open_sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    retain = cycle(rate=capture * mobile * open_sites,
                   per_cycle=[spend(1, mobile), spend(1, open_sites), form(1, occupied)])
    return_mobile = cycle(rate=release * occupied,
                          per_cycle=[spend(1, occupied), form(1, mobile), form(1, open_sites)])


sites = cell.stock(cytosol, "krit1_lattice_sites", U)
occupied = cell.stock(cytosol, "microtubule_bound_krit1", U)
retention = LatticeRetention(mobile=krit, open_sites=sites, occupied=occupied)
parts: tuple[Component, ...] = (retention,)
# Compare 1 U added sites vs none at fixed KRIT1. Count occupied together
# with free, ICAP1-bound and junctional KRIT1. l12_ccm owns shared access.
start: dict[Stock, Quantity] = {sites: 0 * U, occupied: 0 * U}
