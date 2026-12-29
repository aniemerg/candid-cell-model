"""Compare early ATL1 access with and without an ATL3 cohort.

Count tethered in contact totals, two ATL3 monomers and two GTP in
each tether. Fused contacts are shared. Even an unsuccessful attempt
charges two GTP and restores the original contact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_atl1 import contacts, fused
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TubuleFusion(Component):
    source = (
        "Q6DD88 RHEA:19669. PMC10140384 reconstituted human ATL3 "
        "constitutive fusion. Use trans pairs, retaining GTP during "
        "tethering and pooling hydrolysis with product release. Borrow "
        "ATL1 independent 1 U GTP half-loading, equal productive and "
        "failed chances and two attempts/T at unit pair saturation. "
        "Assume mean tether residence 0.5 T, two pools/T competing "
        "access and buffered solvent."
    )
    free: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    pairs = share(free, capacity=limit * free, grant=proportional)
    sites = share(contact, capacity=limit * contact, grant=proportional)
    outcomes = share(tethered, capacity=limit * tethered, grant=proportional)
    binding = parameter(2 / (U * T), nonnegative=True)
    productive = parameter(1 / T, nonnegative=True)
    futile = parameter(1 / T, nonnegative=True)
    _occupancy = donor / (1 * U + donor)
    tether = cycle(rate=binding * free * contact * _occupancy * _occupancy,
                   per_cycle=[move(1, contact, tethered), spend(1, free), spend(2, donor)])
    fuse = cycle(rate=productive * tethered,
                 per_cycle=[move(1, tethered, product), form(1, free), form(2, spent), form(2, pi)],
                 publish_extent=True)
    retry = cycle(rate=futile * tethered,
                  per_cycle=[move(1, tethered, contact), form(1, free), form(2, spent), form(2, pi)],
                  publish_extent=True)


pairs = cell.stock(cytosol, "er_available_atl3_pairs", U)
tethered = cell.stock(cytosol, "er_atl3_gtp_tether", U)
route = TubuleFusion(free=pairs, contact=contacts, tethered=tethered, product=fused, donor=gtp, spent=gdp, pi=phosphate_c)
supply = synthesis(pairs, 0 * U / T, source="Optional ATL3 cohort in pair equivalents.")
loss = degradation(pairs, 0.1 / T, source="Borrow ATL1 10 T lifetime, tethered pair protected.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {pairs: 0 * U, tethered: 0 * U}
