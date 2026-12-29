"""Pulse of DIAPH2 message feeding the common ribosome and ACTB inventories.

R03 O60879 rows 901357 (IBA, polymerization), 844104 (IBA, filament).
Borrow activation dependence from mouse mDia3C (PMID 23034183 Fig 8B,
pyrene-actin fluorescence in arbitrary units), and the active dimer model
from mammalian formin work (PMID 20869367). Isoform equivalence is assumed.
No absolute rates transferred. T and U remain illustrative.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.destinations import filament
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class ForminActivation(Component):
    source = (
        "PMID 23034183: full-length mDia3C alone did not accelerate assembly. "
        "Pool dimerization and RhoD-dependent activation into a first-order "
        "conversion of available subunit equivalents. Assume rapid pairing, "
        "a sustained signal and removal of spent dimers by proteolysis. "
        "Count loss in subunit equivalents. Ignore inactive protein turnover "
        "during the brief pulse. Choose activation faster than loss so activity "
        "persists during message clearance."
    )
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    signal = parameter(0.8 / T, nonnegative=True)
    turnover = parameter(0.2 / T, nonnegative=True)
    activate = cycle(
        rate=signal * inactive * 0.5,
        per_cycle=[spend(2, inactive), form(1, active)],
    )
    degrade = cycle(
        rate=turnover * active,
        per_cycle=[spend(1, active), form(2, products)],
    )


class ForminGrowth(Component):
    source = (
        "O60879 GO:0030041. Assume available ends, profilin and nucleotide. "
        "Use a low-substrate linear approximation: one dimer unit requests "
        "0.5/T of the monomer pool as in the illustrative shared Arp2/3 rule. "
        "The existing ACTB mobilization ceiling also limits this request. "
        "All new polymer is equally accessible to motors."
    )
    active: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    elongation = parameter(0.5 / (U * T), nonnegative=True)
    add = flow(
        source=monomer, target=polymer, rate=elongation * active * monomer, publish_total=True,
    )


message = cell.stock(cytosol, "diaph2_mrna", U)
silent = cell.stock(cytosol, "diaph2_inactive_mrna", U)
engaged = cell.stock(cytosol, "diaph2_ribosomes", U)
inactive = cell.stock(cytosol, "diaph2_inactive_subunits", U)
active = cell.stock(cytosol, "diaph2_active_dimers", U)
products = cell.stock(cytosol, "diaph2_peptide_equivalents", U)
supply = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=inactive,
).named("translate_diaph2")
decay = tr.MessageDecay(message=message, inactive=silent).named("diaph2_decay")
activation = ForminActivation(inactive=inactive, active=active, products=products)
growth = ForminGrowth(active=active, monomer=actb_protein, polymer=filament)
parts: tuple[Component, ...] = (supply, decay, activation, growth)
# No pulse by default. Endogenous abundance remains unspecified.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (message, silent, engaged, inactive, active, products)
}
