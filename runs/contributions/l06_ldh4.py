"""Cytosolic LDH-4 competes for the ATP-generating pyruvate pulse.

Compare turnover on and off and follow l03_pdk4.oxidation.deliver.
Reduction trades one free NADH for one NAD+ while retaining one C3
unit. The reverse flux is explicit. A transient lactate/pyruvate ratio
does not establish equilibrium. Nuclear and matrix coenzymes stay separate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LDH4Exchange(Component):
    source = (
        "CPX-6592 Description and Identifiers (ECO:0005546, paralogy), "
        "one active tetramer of three A and one B. RHEA:23444. Borrow "
        "the proton-inclusive constant 1.11e-11 M discussed in PMC3343042. "
        "At buffered pH 7 divide by 1e-7 M for a dimensionless oxidation "
        "ratio 1.11e-4. Assume dilute common volume, unsaturated substrates "
        "and 0.5/T initial reduction per pyruvate at unit enzyme and NADH. "
        "This sets a synthetic timescale comparable to matrix entry. "
        "Scale excess requests proportionally above 3/T."
    )
    enzyme: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    lactate: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    sharing = share(pyr, capacity=ceiling * pyr, grant=proportional)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * enzyme * pyr * nadh,
        per_cycle=[spend(1, pyr), spend(1, nadh), form(1, lactate), form(1, nad)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=0.000111 * activity * enzyme * lactate * nad,
        per_cycle=[spend(1, lactate), spend(1, nad), form(1, pyr), form(1, nadh)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ldh_a3b1", U)
lactate = cell.stock(cytosol, "lactate", U)
nad = cell.stock(cytosol, "nad_plus", U)
nadh = cell.stock(cytosol, "nadh", U)
exchange = LDH4Exchange(enzyme=active, pyr=pyruvate, lactate=lactate, nad=nad, nadh=nadh)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced subunit supply and assembly.")
loss = degradation(active, 0.05 / T, source="Assume slow tetramer loss over a 4 T pulse.")
parts: tuple[Component, ...] = (exchange, supply, loss)
# Synthetic reduced pulse, deliberately far from a resting free NAD ratio.
start: dict[Stock, Quantity] = {active: 1 * U, lactate: 0 * U, nad: 1 * U, nadh: 1 * U}
