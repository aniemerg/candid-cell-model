"""Compare junction protection at fixed tetramer and varying RhoA-GTP.
Count one tetramer per basal or enhanced cap, one spectrin and one
filament unit per occupied junction. Count four phosphates per marked
tetramer including those in caps until reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_adducin import available, junction
from runs.contributions.l12_rock2 import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdducinModification(Component):
    source = (
        "PMID 10209029, Rho kinase phosphorylation of alpha-adducin "
        "at Thr445/480 increases actin binding in vitro. Transfer to "
        "ROCK2 and CPX-2638, assume both alpha chains fully modified "
        "in one effective encounter. Use l12_rock2 unit Rho half-scale "
        "and trace substrate approximation with one tetramer per 4 T "
        "at unit inputs. Borrow 4 T free reset with buffered phosphatase. "
        "Assume doubled junction capture with unchanged dissociation "
        "and no further scaffold recruitment during this pulse."
    )
    enzyme: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.15 / T, nonnegative=True)
    modify = cycle(rate=activity * enzyme * free * atp * rho / (1 * U + rho),
                   per_cycle=[move(1, free, marked), move(4, atp, adp)], publish_extent=True)
    reset = cycle(rate=recovery * marked, per_cycle=[move(1, marked, free), form(4, pi)])
    bind = cycle(rate=capture * marked * site, per_cycle=[move(1, marked, cap), spend(1, site)])
    detach = cycle(rate=release * cap, per_cycle=[move(1, cap, marked), form(1, site)])


marked = cell.stock(cytosol, "rock_marked_cpx2638", U)
cap = cell.stock(cytosol, "rock_marked_cpx2638_spectrin_actb", U)
parts: tuple[Component, ...] = (
    AdducinModification(enzyme=kinase, rho=signal, free=available, marked=marked,
                         site=junction, cap=cap, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U, cap: 0 * U}
