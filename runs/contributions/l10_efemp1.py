"""Q12805. Conditional extracellular fibulin-3 cohort. Compare EGF
capture and HRAS exchange at equal surface EGFR and GRB2-SOS1.
Retain ligand identity through reset. Count two receptor chains and
two ligands per pair or docked state, one adaptor complex per docking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_egfr_mek2 import soluble, gef, phosphate_c, atp_c, adp_c
from runs.contributions.l09_egf import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibulinRelay(Component):
    source = (
        "PMID 19804359 human pancreatic cell line supports competition "
        "with EGF and EGFR Y1068 phosphorylation. Extrapolate only "
        "conditionally to normal tissue. Assume two ligands per pair "
        "and l09_egf 1/(U T) capture, 0.5/T off rates. Resolve one "
        "effective pY1068 site with l07_egfr_mek2 1 T unit-input "
        "docking and reset. No assignment to the Cbl sorting route."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * ligand * receptor,
                 per_cycle=[move(1, receptor, bound), spend(1, ligand)])
    free = cycle(rate=off * bound, per_cycle=[move(1, bound, receptor), form(1, ligand)])
    assemble = cycle(rate=binding * bound * bound, per_cycle=[spend(2, bound), form(1, pair)])
    split = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(2, bound)])
    engage = cycle(rate=marking * pair * adaptor * atp,
                   per_cycle=[move(1, pair, docked), spend(1, adaptor), move(1, atp, adp)])
    release = cycle(rate=reset * docked,
                    per_cycle=[move(1, docked, pair), form(1, delivered), form(1, pi)], publish_extent=True)


ligand, bound, pair, docked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_efemp1", "efemp1_egfr", "efemp1_egfr_pair", "efemp1_egfr_py1068_grb2_sos1",
))
parts: tuple[Component, ...] = (
    FibulinRelay(ligand=ligand, receptor=surface, bound=bound, pair=pair, adaptor=soluble,
                 docked=docked, delivered=gef, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=bound).named("efemp1_egfr_access"),
    Access(pool=pair).named("efemp1_egfr_pair_access"),
    Access(pool=soluble).named("egfr_grb2_sos1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
