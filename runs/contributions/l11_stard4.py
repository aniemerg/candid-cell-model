"""A common soluble pocket exchanges sterol with three membranes.

Supply surface cholesterol through SCARB1 and compare SOAT1 substrate
and GRAMD1B capture as recycling-endosome loading develops. Count
one sterol per occupied carrier plus all three accessible pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l03_osbpl2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SterolEncounter(Component):
    source = (
        "Q96DR4 RHEA:39747, PMC5391187 U2OS-SRA bidirectional surface "
        "and recycling compartment sterol exchange. Include ER access "
        "as a hypothesis based on the annotated ER location. "
        "Assume a well-mixed carrier losing memory of the donor, equal "
        "accessible membrane capacities and one lipid per pocket. "
        "Borrow GRAMD1B unit capture and 1 T total residence split "
        "equally across destinations. No ATP coupling."
    )
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter((1 / 3) / T, nonnegative=True)
    take = cycle(rate=capture * free * membrane,
                 per_cycle=[move(1, free, loaded), spend(1, membrane)], publish_extent=True)
    give = cycle(rate=release * loaded,
                 per_cycle=[move(1, loaded, free), form(1, membrane)], publish_extent=True)


class PocketAccess(Component):
    source = "Assume up to three encounter demands/T plus free turnover."
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    free_access = share(free, capacity=limit * free, grant=proportional)
    bound_access = share(loaded, capacity=limit * loaded, grant=proportional)


free, loaded, recycling = (
    cell.stock(cytosol, name, U) for name in ("free_stard4", "cholesterol_stard4", "erc_cholesterol")
)
parts: tuple[Component, ...] = (
    PocketAccess(free=free, loaded=loaded),
    *(SterolEncounter(free=free, loaded=loaded, membrane=lipid).named("stard4_" + label)
      for label, lipid in (("er", cholesterol), ("surface", surface), ("erc", recycling))),
    synthesis(free, 0 * U / T, source="Optional transfer protein pulse."),
    degradation(free, 0.1 / T, source="Assume 10 T mean free lifetime with protection during transfer."),
)
start: dict[Stock, Quantity] = {free: 0 * U, loaded: 0 * U, recycling: 0 * U}


# STARD4 (UniProt Q96DR4, RHEA:39747) supplies the cytosol pool read by PocketAccess.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "STARD4", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
