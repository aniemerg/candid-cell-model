"""Optional glutathione tracer bookkeeping on the cytosolic ER face.

Compare GSTO1 actin recovery at fixed modified actin and a finite
generic RCl pulse. One glutathione remains in each conjugate, summed
alongside GSH, twice GSSG and other conjugates. Count free chloride
and its initially attached equivalent. No particular endogenous
substrate assigned. Omit export of the conjugate over this interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_slc6a14 import chloride_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MicrosomalConjugation(Component):
    source = (
        "P10620 RHEA:16437 selects halide displacement. PMID 20727966 "
        "MCF7 MGST1 activity context. Choose chloride and buffer H+. "
        "Borrow GSTO1 1 U saturation scales and 2/T per available site "
        "as illustrative values. Exclude mitochondrial enzyme. PMID "
        "29449567 Data 2 row 5986 total hepatocyte half-lives 125.057 "
        "and 122.533 h lack ER resolution and a physical T mapping."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    halide: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    _occupied = active * substrate / (substrate + 1 * U) * reduced / (reduced + 1 * U)
    transfer = cycle(rate=turnover * _occupied,
                     per_cycle=[move(1, substrate, conjugate), spend(1, reduced), form(1, halide)],
                     publish_extent=True)


active = cell.stock(cytosol, "er_mgst1_active_sites", U)
substrate = cell.stock(cytosol, "generic_glutathione_rcl_tracer", U)
conjugate = cell.stock(cytosol, "generic_glutathione_sr_tracer", U)
parts: tuple[Component, ...] = (
    MicrosomalConjugation(active=active, substrate=substrate, reduced=gsh,
                          conjugate=conjugate, halide=chloride_in),
    synthesis(active, 0.05 * U / T, source="Steady unit supply including assembly."),
    degradation(active, 0.05 / T, source="Assume 20 T ER residence as for GPAT3."),
)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, conjugate: 0 * U}
