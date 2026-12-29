"""R-HSA-9036727, GYG1-bearing lysosomal glycogen. Human GAA
linkage recognition, doi:10.1038/s41467-017-01263-3. Track a local
pair with an exposed alpha-1,6 cap on a terminal alpha-1,4 residue.
Cleavage exposes the latter to l09_gaa. Retain GYG1 and uncounted
polymer together through both cuts, with the second tracer detached
from scaffold bookkeeping at exposure. Vary this optional cargo and
compare glucose reaching SLC45A1. Count two glucosyl equivalents
in each intact pair, one in ends and one per recovered glucose.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_gaa import acid, ends, enzyme, lumen, lysosome
from runs.nuclear_inventory import cell


class GlycogenDebranching(Component):
    source = (
        "Borrow l09_gaa acid and substrate midpoints at 1 U. "
        "Assume slower branch cleavage at 0.1/T for an accessible "
        "patch. No transfer of disaccharide kinetics to polymer. "
        "Buffer water and neglect competition at tracer load."
    )
    catalyst: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    linear: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    acidity: Stock = reads_amount(U)
    maximum = parameter(0.1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    threshold = parameter(1 * U, within=(0.001, 1000))
    remove = cycle(rate=maximum * catalyst * cap / (half + cap) * acidity / (threshold + acidity),
                   per_cycle=[move(1, cap, core), form(1, glucose), form(1, linear)],
                   publish_extent=True)


branch = cell.stock(lysosome, "gyg1_glycogen_branch_tracer_pair", U)
residual = cell.stock(lysosome, "gyg1_residual_glycogen_scaffold", U)
parts: tuple[Component, ...] = (
    GlycogenDebranching(catalyst=enzyme, cap=branch, core=residual, linear=ends,
                        glucose=lumen, acidity=acid),
)
start: dict[Stock, Quantity] = {branch: 0 * U, residual: 0 * U}
