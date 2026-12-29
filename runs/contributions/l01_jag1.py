"""P78504, PMID 20720151 Jagged1 trans-endocytosis and PMC2781502
ligand-dependent NOTCH1 S2 processing. For a Jagged-only comparison
disable the existing saturating Delta cleavage and omit Delta-specific
DTX4 input. Compare APH1A substrate delivery across neighbor contacts.
Each used JAG1 site retains one NOTCH1 ectodomain outside the cell.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import surface, adam10, stub
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JaggedContact(Component):
    source = (
        "Assume one competent neighboring ligand per receptor and "
        "permissive pulling. Collapse extraction and ADAM10 processing "
        "into one commitment at the basal S2 scale. Borrow 1 T unit "
        "capture and 2 T residence. Omit sender recycling and energy."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * ligand * receptor, per_cycle=[move(1, ligand, engaged), spend(1, receptor)])
    escape = cycle(rate=off * engaged, per_cycle=[move(1, engaged, ligand), form(1, receptor)])
    cleavage = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=cleavage * protease * engaged,
                per_cycle=[move(1, engaged, exported), form(1, remaining)], publish_extent=True)


ligand = cell.stock(cytosol, "opposing_jag1", U)
engaged = cell.stock(cytosol, "jag1_notch1_trans", U)
exported = cell.stock(cytosol, "neighbor_jag1_notch1_ectodomain", U)
parts: tuple[Component, ...] = (
    JaggedContact(ligand=ligand, receptor=surface, engaged=engaged, protease=adam10,
                  remaining=stub, exported=exported),
    Access(pool=engaged).named("jag1_notch1_access"),
    # l01_lfng_jag1 engages the same ligand on Fringe-modified receptors.
    Access(pool=ligand).named("opposing_jag1_access"),
)
start: dict[Stock, Quantity] = {ligand: 0 * U, engaged: 0 * U, exported: 0 * U}
