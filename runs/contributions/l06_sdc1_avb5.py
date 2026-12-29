"""Compare vitronectin uptake and FGF2 presentation as mobile SDC1
varies. Count one receptor and syndecan per pair. Rapid SDC1 release
at ligand capture hands the same bound integrin to clathrin uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_sdc1 import surface
from runs.contributions.l02_vtn_uptake import receptor, vtn, bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanAssistance(Component):
    source = (
        "R-HSA-2731081 PMID 16720645 B82L fibroblast adhesion assays "
        "motivate SDC1-dependent alphaVbeta5 activity. Assume a 1:1 "
        "primed pool with 1 T unit encounter, 2 T residence, and "
        "twofold ligand capture versus l02_vtn_uptake. Exclude "
        "simultaneous collagen binding over this brief encounter."
    )
    receptor: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(2 / (U*T), nonnegative=True)
    prime = cycle(rate=bind * receptor * core, per_cycle=[move(1, receptor, pair), spend(1, core)])
    release = cycle(rate=off * pair, per_cycle=[move(1, pair, receptor), form(1, core)])
    handoff = cycle(rate=capture * pair * ligand,
                    per_cycle=[move(1, pair, engaged), spend(1, ligand), form(1, core)], publish_extent=True)


pair = cell.stock(cytosol, "sdc1_avb5", U)
parts: tuple[Component, ...] = (
    Access(pool=receptor).named("surface_avb5_access"),
    Access(pool=pair).named("sdc1_avb5_access"),
    SyndecanAssistance(receptor=receptor, core=surface, pair=pair, ligand=vtn, engaged=bound),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
