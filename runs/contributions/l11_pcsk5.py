"""At matched PCSK9 delivery vary pericellular PC5/6A and compare
LDLR recycling and native LDL uptake. Both fragments remain in one
processed equivalent. Count a PCSK9 and LDLR per commitment, keeping
processed and intact ligands in separate terminal stocks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_ldlr import ligand, surface, pit, sorting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PcFiveProcessing(Component):
    source = (
        "Q92824 PMID 16912035 and PMC3039354 hepatocyte work. Select "
        "a supplemental surface-accessible PC5/6A route for free PCSK9. "
        "Furin generally dominates in hepatocytes. Assume dilute cleavage "
        "at 0.1/T per unit enzyme with buffered water. PMID 23135270 "
        "recombinant furin-cleaved PCSK9 retains its fragments and binds "
        "LDLR with twofold reduced affinity. Assume comparable cleavage "
        "product and map the affinity ratio to half the low-dose sorting "
        "coefficient, a hypothesis. No annexin capture after processing."
    )
    protease: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    cleavage = parameter(0.1 / (U * T), nonnegative=True)
    relative = parameter(0.5, nonnegative=True)
    cut = cycle(rate=cleavage * protease * intact,
                per_cycle=[move(1, intact, processed)], publish_extent=True)
    divert = cycle(rate=relative * sorting.uptake * receptor * (1 + sorting.pit_scale * adaptor)
                   * sorting.routing * processed / 2,
                   per_cycle=[move(1, receptor, terminal), spend(1, processed)], publish_extent=True)


active = cell.stock(cytosol, "pericellular_active_pc5a", U)
cut = cell.stock(cytosol, "surface_cleaved_pcsk9", U)
committed = cell.stock(cytosol, "lysosome_bound_cleaved_pcsk9_ldlr", U)
parts: tuple[Component, ...] = (
    PcFiveProcessing(protease=active, intact=ligand, processed=cut, receptor=surface,
                     adaptor=pit, terminal=committed),
    synthesis(active, 0 * U / T, source="Optional mature secreted PC5/6A input."),
    degradation(active, 0.05 / T, source="Borrow the 20 T pericellular MMP7 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, cut, committed)}
