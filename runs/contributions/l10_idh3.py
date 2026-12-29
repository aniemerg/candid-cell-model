"""Illustrative IDH3 pulse competing with matrix ALDH2 for oxidized NAD.

NADH disposal by respiration relieves product inhibition. Count whole
active assemblies. The IDH3A hepatocyte half-lives of 110.708 and
118.189 h (PMID 29449567 Data 2) do not resolve assembled lifetime
or map hours to T. Specific activities of partial complexes (PMID
28139779) are likewise not rates for this holoenzyme pool.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_exchange import adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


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
        "and competitive inhibition by NADH. PMID 29453450 reports "
        "inhibition in human subcomplexes and alpha2-beta-gamma and "
        "dual occupancy in alpha-gamma. Assume unit U half scales at "
        "both sites, borrowing the mechanism for the holoenzyme. "
        "Retain 0.6/T at 1 U NAD, zero NADH and saturating substrate."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    ketoacid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(1.2 / T, nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    half = parameter(4 * U, within=(0.001, 1000))
    affinity_ratio = parameter(3.54 / 0.43, nonnegative=True)
    _occupancy = oxidized / (1 * U + oxidized + reduced)
    _signal = sensitivity * activator / (1 + sensitivity * reduced)
    convert = cycle(
        rate=activity * enzyme * _occupancy * substrate / (
            substrate + half * (1 + _signal)
            / (1 + affinity_ratio * _signal)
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
parts: tuple[Component, ...] = (
    access, idh3,
    synthesis(active, 0.05 * U / T, source="Assume balanced matrix assembly at 1 U."),
    degradation(active, 0.05 / T, source="Assume 20 T mean lifetime, slow relative to catalysis."),
)
# A separate pulse experiment adds isocitrate. No background carbon is tracked.
start: dict[Stock, Quantity] = {active: 1 * U, isocitrate: 0 * U, alpha_ketoglutarate: 0 * U, co2: 0 * U}
