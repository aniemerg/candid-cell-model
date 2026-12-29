"""O43525 RHEA:29463. Optional neuronal M-channel pulse.
PMID 12670425 supports loss of KCNQ activity after PIP2 hydrolysis.
PMID 28793216 characterizes KCNQ2/3 with and without SMIT1. Select
the unassociated cohort and assume 2:2 heterotetramers, without
assuming an obligatory ratio. Omit homomers and mixed assemblies.

Compare potassium pump recovery at fixed KCNQ2 and variable KCNQ3
after the same PLC pulse. Each delivered channel counts two units of
each subunit. Retain all chains over the short window. One outward
potassium event decreases cytosolic and increases external K equally.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MChannel(Component):
    source = (
        "Use an encounter between subunit pairs to approximate assembly "
        "and delivery at 1/T for two units each. Assume fixed outward "
        "voltage drive and fast lipid gating without appreciable depletion. "
        "Borrow KCNQ1 1 U occupancy scale and open permeability."
    )
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    delivery = parameter(0.25 / (U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    assemble = cycle(rate=delivery * two * three,
                     per_cycle=[spend(2, two), spend(2, three), form(1, surface)], publish_extent=True)
    efflux = flow(source=inside, target=outside,
                  rate=permeability * surface * inside * lipid / (half + lipid), publish_total=True)


two = cell.stock(cytosol, "available_kcnq2", U)
three = cell.stock(cytosol, "available_kcnq3", U)
surface = cell.stock(cytosol, "surface_kcnq2_kcnq3", U)
route = MChannel(two=two, three=three, surface=surface, lipid=pip2,
                 inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {two: 0 * U, three: 0 * U, surface: 0 * U}
