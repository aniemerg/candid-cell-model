"""Optional brain or hematopoietic membrane skeleton, in cytosolic equivalents.

R03 CPX-2638 Description and Complex assembly (ECO:0005547, inferred).
Track preassembled alpha-beta tetramers (roster P35611(2), P35612(2)).
A junction represents one spectrin site and one ACTB filament unit. Capping
protects this unit from dissociation until adducin leaves. This illustrative
1:1:1 accounting omits additional spectrin recruitment and end geometry.
All rates and capacities are synthetic. No added cohort in the default run,
without inferring endogenous abundance.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SkeletonJunction(Component):
    source = "CPX-2638 Description. Assume reversible basal spectrin association before capping."
    polymer: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(polymer, capacity=ceiling * polymer, grant=proportional)
    assembly = parameter(0.7 / (U * T), nonnegative=True)
    loss = parameter(0.6 / T, nonnegative=True)
    join = cycle(rate=assembly * polymer * sites,
                 per_cycle=[spend(1, polymer), spend(1, sites), form(1, junction)])
    separate = cycle(rate=loss * junction,
                     per_cycle=[spend(1, junction), form(1, polymer), form(1, sites)])


class AdducinCap(Component):
    source = "CPX-2638 Description. Only the spectrin-actin complex recruits this cap."
    junction: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(junction, capacity=ceiling * junction, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.15 / T, nonnegative=True)
    cap = cycle(rate=capture * junction * available,
                per_cycle=[spend(1, junction), spend(1, available), form(1, protected)])
    uncap = cycle(rate=release * protected,
                  per_cycle=[spend(1, protected), form(1, junction), form(1, available)])


sites = cell.stock(cytosol, "spectrin_sites", U)
junction = cell.stock(cytosol, "spectrin_actb", U)
available = cell.stock(cytosol, "cpx2638_available", U)
protected = cell.stock(cytosol, "cpx2638_spectrin_actb", U)
skeleton = SkeletonJunction(polymer=filament, sites=sites, junction=junction)
adducin = AdducinCap(junction=junction, available=available, protected=protected)
parts: tuple[Component, ...] = (skeleton, adducin)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, junction, available, protected)}
