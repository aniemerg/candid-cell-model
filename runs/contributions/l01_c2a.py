"""Reactome R-HSA-9998414, inferred human C2a in motile cilia.

Compare return of tubulin to IFT74 with and without a C2a cohort. Add
each decorated state twice to the delivered-tubulin balance and once to
SPAG16. C2a does not displace the projection on the opposite singlet.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spag16 import joined
from runs.contributions.l12_spag17 import base, scaffold, six, seventeen
from runs.nuclear_inventory import cell


class CentralContact(Component):
    source = (
        "PMIDs 35578023 and 33988244, algal central apparatus structure "
        "and FAP70 localization. Count one cooperative MYCBPAP-centered "
        "C2a set including CFAP70, copy numbers unresolved. Assume the "
        "SPAG6 and SPAG17 steps retain their ordering and kinetics with "
        "C2a present. Borrow those same rates for reversible C2a capture. "
        "Require projection release before SPAG16 detachment."
    )
    segment: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    attach = cycle(rate=capture * segment * partner,
                   per_cycle=[move(1, segment, complex_pool), spend(1, partner)], publish_extent=True)
    detach = cycle(rate=off * complex_pool,
                   per_cycle=[move(1, complex_pool, segment), form(1, partner)])


class CentralAccess(Component):
    source = "Borrow the shared central apparatus 2/T allocation ceiling."
    pool: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)


projection, early, middle, full = (
    cell.stock(cilium, name, U) for name in (
        "mycbpap_c2a_sets", "spag16_c2a", "spag16_spag6_c2a", "spag16_spag6_spag17_c2a",
    )
)
parts: tuple[Component, ...] = (
    CentralContact(segment=joined, partner=projection, complex_pool=early).named("c2a_early"),
    CentralContact(segment=base, partner=projection, complex_pool=middle).named("c2a_middle"),
    CentralContact(segment=scaffold, partner=projection, complex_pool=full).named("c2a_full"),
    CentralContact(segment=early, partner=six, complex_pool=middle).named("c2a_spag6"),
    CentralContact(segment=middle, partner=seventeen, complex_pool=full).named("c2a_spag17"),
    *(CentralAccess(pool=s).named("c2a_access_" + s.key.replace(".", "_"))
      for s in (projection, early, middle, full, scaffold, six, seventeen)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (projection, early, middle, full)}
