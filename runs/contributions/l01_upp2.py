"""Compare lysosomal uridine salvage into UMP versus ribose phosphate
delivery to PGM2 at equal UCK1. Account for one uracil and one pentose
per forward event, with exact reversal and no net phosphate creation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_pnp import ribose
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class UridineExchange(Component):
    source = (
        "O95045 RHEA:24388. PMID 12849978 human UPase-2 assay with "
        "uridine, Km 76 uM and Vmax 4 nmol/min/ug. Assume local uridine "
        "scale 100 uM/U, hence 0.76 U. No measured volume or T conversion. "
        "Borrow PNP 1/T and 2/T unit scales as illustrative limiting "
        "turnovers, other half-scales 1 U. Shared reversible occupancy "
        "denominator, omitted cross complexes and unknown equilibrium. "
        "PMID 21855639, count only reduced competent sites in this pulse."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    km = parameter(0.76 * U, within=(0.001, 1000))
    scale = parameter(1 * U, within=(0.001, 1000))
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    _u = substrate / km
    _p = phosphate / scale
    _b = base / scale
    _r = sugar / scale
    _den = (1 + _u) * (1 + _p) + _b + _r + _b * _r
    split = cycle(rate=forward * enzyme * _u * _p / _den,
                  per_cycle=[move(1, substrate, base), move(1, phosphate, sugar)], publish_extent=True)
    rebuild = cycle(rate=reverse * enzyme * _b * _r / _den,
                    per_cycle=[move(1, base, substrate), move(1, sugar, phosphate)], publish_extent=True)


active = cell.stock(cytosol, "active_upp2", U)
uracil = cell.stock(cytosol, "uracil", U)
# UPP2 (UniProt O95045, RHEA:24388) supplies the cytosol pool read by UridineExchange.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "UPP2", active, 0 * U / T,
    source='Optional kidney-enriched active UPP2 pulse.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    UridineExchange(enzyme=active, substrate=uridine, phosphate=phosphate_c, base=uracil, sugar=ribose),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow PNP 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, uracil: 0 * U}
start.update(expression_birth.start)
