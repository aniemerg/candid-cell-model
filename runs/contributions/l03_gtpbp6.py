"""O43824 RHEA:19669, PMIDs 33264405 and 34135319.

Model the recycling role of human GTPBP6 on an additional vacant
55S cohort. Borrow preference for unoccupied particles from heterologous
splitting assays. Exclude peptidyl-tRNA-bearing rescue substrates.
Release 28S upon splitting and retain the 39S until factor departure.
Assign one GTP hydrolysis to reset as an explicit timing assumption.
Do not require chemical hydrolysis at the moment of separation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l06_mterf4 import mature_large
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class VacantParticleRecycling(Component):
    source = (
        "Assume linear dilute encounter with GTP and 55S, 1 T mean "
        "capture at unit pools, then 1 T residence like MTRFR rescue. "
        "Bound GTP and GTPBP6 are retained together. Assume 2/T total "
        "free factor exit ceiling, water and protons buffered."
    )
    factor: Stock = reads_amount(U)
    monosome: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=ceiling * factor, grant=proportional)
    split = cycle(
        rate=capture * factor * monosome * gtp,
        per_cycle=[spend(1, factor), spend(1, monosome), spend(1, gtp),
                   form(1, held), form(1, small)], publish_extent=True,
    )
    recycle = cycle(
        rate=reset * held,
        per_cycle=[spend(1, held), form(1, large), form(1, factor), form(1, gdp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(matrix, "free_gtpbp6", U)
vacant = cell.stock(matrix, "vacant_mito_55s", U)
held = cell.stock(matrix, "gtpbp6_gtp_39s", U)
route = VacantParticleRecycling(factor=active, monosome=vacant, held=held, small=small,
                                large=mature_large, gtp=gtp, gdp=gdp, pi=phosphate)
# GTPBP6 (UniProt O43824, RHEA:19669) supplies the matrix pool read by
# VacantParticleRecycling.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "GTPBP6", active, 0.1 * U / T,
    source='Assume matrix delivery balances one free unit.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow MTRFR pair lifetime of 10 T."),
)
# Vacant plus held plus released 39S counts the original 55S input.
start: dict[Stock, Quantity] = {active: 1 * U, vacant: 0 * U, held: 0 * U}
start.update(expression_birth.start)
