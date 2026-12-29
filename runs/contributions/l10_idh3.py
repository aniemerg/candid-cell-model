"""Illustrative IDH3 pulse competing with matrix ALDH2 for oxidized NAD.

NADH here measures available reducing equivalents. Respiration is not inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_exchange import adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixNADAccess(Component):
    source = "Synthetic maximum turnover per oxidized equivalent, shared in proportion to demand."
    available: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    allocation = share(available, capacity=capacity * available, grant=proportional)


class IsocitrateOxidation(Component):
    source = (
        "R03 CPX-553 Description and RHEA:23632 cross-reference, mitochondrial "
        "oxidative decarboxylation activated by ADP. ECO:0000353 concerns physical "
        "interaction. Assume a matrix pool, one NADH per isocitrate, buffered "
        "protons and Mn. ADP acts without net draw. ATP inhibition omitted. "
        "doi:10.1038/s41421-020-00220-7 Table 2, purified wild-type human "
        "heterooctamer: citrate + ADP reduced isocitrate S0.5 from 3.54 to "
        "0.43 mM at similar Vmax. Borrow the ratio only. With permissive "
        "citrate assume saturating ADP response, simple substrate saturation "
        "and linear NAD dependence. All U and T scales are synthetic."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    ketoacid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.6 / (U * T), nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    half = parameter(4 * U, within=(0.001, 1000))
    affinity_ratio = parameter(3.54 / 0.43, nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * oxidized * substrate / (
            substrate + half * (1 + sensitivity * activator)
            / (1 + affinity_ratio * sensitivity * activator)
        ),
        per_cycle=[
            spend(1, substrate), spend(1, oxidized),
            form(1, reduced), form(1, ketoacid), form(1, gas),
        ],
        publish_extent=True,
    )


# During the short pulse assume balanced replacement of mature heterooctamers.
# A single active stock absorbs translation, import and assembly.
active = cell.stock(matrix, "active_idh3", U)
isocitrate = cell.stock(matrix, "isocitrate", U)
alpha_ketoglutarate = cell.stock(matrix, "alpha_ketoglutarate", U)
co2 = cell.stock(matrix, "co2", U)
access = MatrixNADAccess(available=nad)
idh3 = IsocitrateOxidation(
    enzyme=active, substrate=isocitrate, oxidized=nad, reduced=nadh, activator=adp_m,
    ketoacid=alpha_ketoglutarate, gas=co2,
)
parts: tuple[Component, ...] = (access, idh3)
# A separate pulse experiment adds isocitrate. No background carbon is tracked.
start: dict[Stock, Quantity] = {active: 1 * U, isocitrate: 0 * U, alpha_ketoglutarate: 0 * U, co2: 0 * U}
