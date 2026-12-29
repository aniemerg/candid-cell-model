"""Compare EPN3 lipid capture with and without phogrin during fusion.

Count phosphoinositide backbones and one Pi per hydrolysis. Retain a
single unresolved monophosphate rather than identifying which position
was removed. No receptor phosphotyrosine substrate assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cadps2 import fused
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhogrinExposure(Component):
    source = (
        "Q92932. PMC2856256 reports phogrin hydrolysis of short-chain "
        "PI(4,5)P2 and changes in plasma membrane PI(4,5)P2 in beta "
        "cells. Protein phosphatase activity uncertain. Select intact "
        "phogrin in a dense-core cohort. Assume persistent surface "
        "access proportional to fused membrane up to 1 U half access. "
        "Use 1/T turnover at unit lipid and full exposure, matching "
        "EPN3 capture. Buffer water and ignore further hydrolysis."
    )
    enzyme: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = cycle(
        rate=activity * enzyme * substrate * membrane / (1 * U + membrane),
        per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "dense_core_active_ptprn2", U)
product = cell.stock(cytosol, "surface_unresolved_pi4p_or_pi5p", U)
route = PhogrinExposure(enzyme=active, membrane=fused, substrate=pip2, product=product, pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional granule-associated cohort.")
loss = degradation(active, 0.05 / T, source="Assume slow replacement over 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}
