"""Cytosolic fatty acid buffering coupled to a reversible surface flux.

P07148 GO:0005504 and GO:0015909. PMID 21757748 human FABP1 structures
resolve apo, intermediate and palmitate-loaded forms. Represent two
successive ligand additions. Keep the actual membrane crossing separate
from soluble FABP1 binding. No specific transmembrane pore assigned.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PalmitateBuffer(Component):
    source = (
        "Assume equal effective volumes and dilute exchange of accessible "
        "fatty acid. FABP1 lowers free palmitate available for backflux "
        "and ACSL1, releasing it later. Hold carrier total fixed over "
        "redistribution. Exclude esterified lipids and lysosomal palmitate."
    )
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    # Synthetic shared encounter rate. Let the second site release
    # twice as fast as the first to explore unequal retention.
    passage = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    first_off = parameter(0.25 / T, nonnegative=True)
    second_off = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    # l08_fabp1_nuclear now withdraws loaded carrier into the nucleus
    # alongside this cycle, so the owner carries their allocation too.
    # Borrow the same ceiling for the two loaded forms.
    single_access = share(single, capacity=ceiling * single, grant=proportional)
    double_access = share(double, capacity=ceiling * double, grant=proportional)
    enter = flow(source=bath, target=free, rate=passage * bath, publish_total=True)
    exit_cell = flow(source=free, target=bath, rate=passage * free, publish_total=True)
    bind_first = cycle(rate=association * free * apo,
                       per_cycle=[spend(1, free), spend(1, apo), form(1, single)])
    bind_second = cycle(rate=association * free * single,
                        per_cycle=[spend(1, free), spend(1, single), form(1, double)])
    release_second = cycle(rate=second_off * double,
                           per_cycle=[spend(1, double), form(1, single), form(1, free)])
    release_first = cycle(rate=first_off * single,
                          per_cycle=[spend(1, single), form(1, apo), form(1, free)])


bath = cell.stock(cytosol, "exchangeable_palmitate_outside", U)
apo = cell.stock(cytosol, "apo_fabp1", U)
single = cell.stock(cytosol, "fabp1_one_palmitate", U)
double = cell.stock(cytosol, "fabp1_two_palmitates", U)
binding = PalmitateBuffer(bath=bath, free=palmitate, apo=apo, single=single, double=double)
parts: tuple[Component, ...] = (binding,)
# Compare 1 U bath with and without 0.5 U apo. Count double twice for
# fatty acid but once for protein. Include PNPLA2 release and ACSL1 use.
start: dict[Stock, Quantity] = {bath: 0 * U, apo: 0 * U, single: 0 * U, double: 0 * U}
