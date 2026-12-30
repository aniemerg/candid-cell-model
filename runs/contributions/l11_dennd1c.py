"""Vary DENND1C at fixed GDP-Rab35 and filament to compare AP2
recycling competence with fascin recruitment and MYO6 track supply.
Count cortical Rab35-GTP separately from the endosomal active pool.
Hydrolysis returns one GDP-bearing Rab and releases one phosphate.
Count one filament unit per newly singly engaged fascin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.destinations import filament
from runs.contributions.l01_fscn1 import free, single
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dennd1a import inactive, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalRab35(Component):
    source = (
        "Q8IV53 PMID 22072793 DENND1C couples Rab35 activation to "
        "actin and colocalizes with fascin. Assume one shared GDP form "
        "after reset, separate cortical GTP cohort, and rapid GEF "
        "localization on sparse sites without appreciable filament "
        "sequestration. Hypothesize extra fascin capture into the "
        "existing first-site state. Use 1 U recruitment midpoints, "
        "DENND1A unit exchange, unit fascin encounter and intrinsic "
        "0.25/T reset as for MCC. Buffer water."
    )
    enzyme: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    fascin: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=exchange * enzyme * resting * donor * actin / (1 * U + actin),
                     per_cycle=[move(1, resting, local), move(1, donor, displaced)], publish_extent=True)
    reset = cycle(rate=hydrolysis * local, per_cycle=[move(1, local, resting), form(1, pi)])
    recruit = cycle(rate=binding * fascin * actin * local / (1 * U + local),
                    per_cycle=[move(1, fascin, captured), spend(1, actin)], publish_extent=True)


gef = cell.stock(cytosol, "recruitable_dennd1c", U)
cortical = cell.stock(cytosol, "cortical_rab35_gtp", U)
parts: tuple[Component, ...] = (
    CorticalRab35(enzyme=gef, actin=filament, resting=inactive, local=cortical, donor=gtp,
                  displaced=gdp, pi=phosphate_c, fascin=free, captured=single),
    synthesis(gef, 0 * U / T, source="Optional cortical DENND1C supply."),
    degradation(gef, 0.1 / T, source="Borrow DENND1A 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {gef: 0 * U, cortical: 0 * U}


# DENND1C (UniProt Q8IV53, GO:0005085) supplies the cytosol pool read by CorticalRab35.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "DENND1C", gef, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
