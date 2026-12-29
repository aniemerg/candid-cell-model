"""Conditional PLPP4 access to a surface phosphatidate cohort.

Compare DGKA demand at matched PLD2 input with and without phosphatase.
Follow one diacylglycerol backbone across DGPP, PA and DAG. Each
hydrolysis releases one phosphate. Rephosphorylation by DGKA consumes
ATP. Supply DGPP only for an explicit substrate comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pa, dag
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipidPhosphateRemoval(Component):
    source = (
        "Q5VZY2 RHEA:27449 PMID 17590538. Human DPPL1 apparent "
        "Km 104 and 506 micromolar for dioctanoyl DGPP and PA. "
        "Borrow ratio only for shared membrane substrates at assumed "
        "1 U PA midpoint and 1/T turnover. Assume access to the same "
        "cytosol-facing patch as DGKA, with leaflet localization and "
        "endogenous DGPP supply unresolved. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _preferred = (506 / 104) * diphosphate
    _scale = turnover * enzyme / (1 * U + _preferred + mono)
    first = cycle(rate=_scale * _preferred,
                  per_cycle=[move(1, diphosphate, mono), form(1, pi)], publish_extent=True)
    second = cycle(rate=_scale * mono,
                   per_cycle=[move(1, mono, lipid), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "surface_accessible_plpp4", U)
dgpp = cell.stock(cytosol, "surface_diacylglycerol_diphosphate", U)
reaction = LipidPhosphateRemoval(enzyme=active, diphosphate=dgpp, mono=pa, lipid=dag, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional colocalized membrane cohort only."),
    degradation(active, 0.05 / T, source="Borrow illustrative INPP5K lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dgpp: 0 * U}
