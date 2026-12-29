"""Transient IFT122 occupancy couples two optional ciliary pathways.

Q86VG3 rows 517754 and 517756, PMID 30476139. C11ORF74 binds IFT122
and BBSome entry was impaired in knockout cells. Use existing BBS2 as
a proxy and gate its existing entry only. Exclusive occupancy with TULP3
is a capacity hypothesis, not evidence of overlapping binding epitopes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_nphp5 import waiting
from runs.contributions.l11_tulp3 import core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IftapRecruitment(Component):
    source = (
        "Assume one reusable IFTAP per core opportunity. Rapid release "
        "relative to loading keeps most IFTAP mobile. No separate ciliary "
        "IFTAP pool or direct BBS2 interaction inferred."
    )
    available: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    bbs: Stock = reads_amount(U)
    # Match TULP3 loading at unit inputs. Assume two releases/T and one
    # BBS2 entry/T at unit occupancy before NPHP5 and CPLANE constraints.
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    capacity = parameter(1 / T, nonnegative=True)
    access = parameter(1 / (U * T), nonnegative=True)
    allocation = share(core, capacity=capacity * core, grant=proportional)
    admission = share(bbs, capacity=access * engaged * bbs, grant=proportional)
    bind = cycle(rate=capture * available * core,
                 per_cycle=[spend(1, available), spend(1, core), form(1, engaged)])
    detach = cycle(rate=release * engaged,
                   per_cycle=[spend(1, engaged), form(1, available), form(1, core)])


free = cell.stock(cytosol, "mobile_iftap", U)
bound = cell.stock(cytosol, "ift122_bound_iftap", U)
position = IftapRecruitment(available=free, core=core, engaged=bound, bbs=waiting)
parts: tuple[Component, ...] = (position,)
# Add 1 U mobile IFTAP and core to the optional NPHP5/CPLANE pulse.
# Core + bound + TULP3-loaded is conserved over short redistribution.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
