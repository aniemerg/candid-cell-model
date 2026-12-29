"""R-HSA-9033515 PMID 22002062. Interpret targeted ACOX1 supply
as competent full-length chain equivalents. Compare thiolase arrival
at fixed PTS2 import and increasing ACOX1. Count one original chain in
the held substrate and one in the associated B:C product, and one
TYSND1 per held substrate. Include oxidation by either free form.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_catalase import acox1, acyl, enoyl, oxygen, peroxide, peroxisome, local
from runs.contributions.l06_tysnd1 import active
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class OxidaseProcessing(Component):
    source = (
        "Q15067 and J Lipid Res S0022-2275(20)40978-2 support retention "
        "of both cleavage products together. Assume 1 T unit capture "
        "and cleavage as for ACAA1. Assume interrupted turnover only "
        "during occupancy, with identical free-form activity after "
        "cleavage. No routing into the separate LONP2 client pulse."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * enzyme * intact,
                    per_cycle=[move(1, intact, bound), spend(1, enzyme)])
    process = cycle(rate=cleavage * bound,
                    per_cycle=[move(1, bound, processed), form(1, enzyme)], publish_extent=True)
    oxidize = cycle(rate=local.production * processed * ester * gas,
                    per_cycle=[move(1, ester, product), move(1, gas, peroxide)], publish_extent=True)


held = cell.stock(peroxisome, "tysnd1_acox1", U)
processed = cell.stock(peroxisome, "acox1_associated_bc", U)
parts: tuple[Component, ...] = (
    OxidaseProcessing(enzyme=active, intact=acox1, bound=held, processed=processed,
                      ester=acyl, product=enoyl, gas=oxygen, peroxide=peroxide),
    Access(pool=acox1).named("full_length_acox1_access"),
    degradation(processed, 0.1 / T, source="Preserve free ACOX1 lifetime after cleavage."),
)
start: dict[Stock, Quantity] = {held: 0 * U, processed: 0 * U}
