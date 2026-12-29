"""P49356 RHEA:13345. PMID 29140789 supports PDE6D-dependent
sorting of farnesylated INPP5E. Use a finite unprocessed tracer with
one accessible prenylation site. l01_pde6d retains effective background
supply. Substitute this precursor for a preloaded cargo pulse and keep
background supply equal in both comparisons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pde6d import cargo
from runs.contributions.l02_dolichol import fpp, ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CargoPrenylation(Component):
    source = (
        "Count preassembled zinc-competent FNTA:FNTB, separate from "
        "the GGTase complex. Assume subsequent terminal processing is "
        "rapid and cofactors buffered. Borrow GGTase 1/T hazard at "
        "unit active enzyme and donor in the dilute regime."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(rate=transfer * enzyme * precursor * lipid,
                   per_cycle=[move(1, precursor, mature), spend(1, lipid), form(1, ppi)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_fnta_fntb", U)
precursor = cell.stock(cytosol, "unprenylated_inpp5e", U)
reaction = CargoPrenylation(enzyme=active, precursor=precursor, lipid=fpp, mature=cargo, ppi=ppi)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume active heterodimer supply balances 1 U."),
    degradation(active, 0.05 / T, source="Assume 20 T assembled lifetime."),
)
# Each additional cargo retains one C15 group and releases one PPi.
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U}
