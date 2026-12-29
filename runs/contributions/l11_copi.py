"""A retrieval-competent variant of the existing secretory cargo pulse.

Supply a Golgi pulse and set retrieval.recognition to 0.5/(U*U*T) for a
comparison with the ordinary surface-directed cohort. Initially at one U of active ARF1 and free
coat this matches the illustrative onward dispatch hazard, so selection
can go either way. Default recognition is off by design for the original
cargo, not an estimate of endogenous COPI. Return adds to the same ER
stock from which COPII exports. Gross arrival totals can count repeats.
Include loaded and inbound in the whole cargo balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_arf1 import active
from runs.contributions.l11_copii import er, golgi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CopiRetrieval(Component):
    source = (
        "R03 CPX-7970 Description and heteroheptamer (ECO:0005547). "
        "PMID 23177648, structural binding and yeast sorting experiments "
        "support cargo-selective capture. The COPG1-COPZ2 variant favors "
        "late Golgi. Access to retrieval cargo in a pooled Golgi is a "
        "hypothesis, without a variant-specific route assignment. "
        "One reusable capacity unit per cargo equivalent, ignoring coat "
        "turnover during transit. Borrow illustrative COPII release and "
        "transit scales in 1/T. Fusion costs implicit."
    )
    donor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    inbound: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    # PMID 22304919 structural and biochemical data support recruitment
    # by ARF1-GTP at two sites. Assume a linear accessible fraction proxy
    # over the 1 U pulse, without resolving binding or coat residence.
    arf: Stock = reads_amount(U)
    recognition = parameter(0 / (U * U * T), nonnegative=True)
    release = parameter(1.6 / T, nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    package = cycle(
        rate=recognition * arf * donor * free,
        per_cycle=[spend(1, donor), spend(1, free), form(1, coated)],
        publish_extent=True,
    )
    uncoat = cycle(
        rate=release * coated,
        per_cycle=[spend(1, coated), form(1, free), form(1, inbound)],
    )
    restore = flow(source=inbound, target=destination, rate=transit * inbound, publish_total=True)


free = cell.stock(cytosol, "copi_available_capacity", U)
loaded = cell.stock(cytosol, "copi_loaded", U)
inbound = cell.stock(cytosol, "er_bound_surface_protein", U)
retrieval = CopiRetrieval(arf=active, donor=golgi, free=free, coated=loaded, inbound=inbound, destination=er)
# This capacity is spent by the packaging above and by every borrower of
# the same pool: p24 return (l11_p24), the ERGIC and cargo retrieval
# instances (l02_erp44_shuttle, l02_hsp47_ergic, l02_lman1, l02_lrpap1,
# l02_surf4, l11_sacm1l, l11_surf4_epo, l12_ergic_motor) and the
# coatomer-bound ARFGAP3 of l08_arfgap3, which holds a unit while bound.
# Declare the one allocation policy here, in the owner, matching
# copii_capacity_access in l11_copii.
parts: tuple[Component, ...] = (retrieval, Access(pool=free).named("copi_capacity_access"))
start: dict[Stock, Quantity] = {free: 1 * U, loaded: 0 * U, inbound: 0 * U}
