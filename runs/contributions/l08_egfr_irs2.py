"""OPM-P01133-Q9Y4H2. PMID 11488908, EGFR-rich A431 and
reconstituted CHO systems show transient EGFR kinase-dependent
IRS2 tyrosine phosphorylation and associated PI3K activation.
Conditional epithelial comparison with the existing ligand-bound
EGFR dimer as kinase proxy. Do not assign activity to soluble EGF
or a residue from the phosphoproteomics association. Assume one
effective recruiting mark before receptor commitment to Cbl.

Compare IRS1 docking and AKT2 substrate lipid with varying EGF.
Count free, marked and bound IRS2 plus retired free scaffold.
One shared PI3K per bound adaptor. Count one ATP per IRS2 mark
and per PIP2 converted to PIP3, with Mg and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import path, pip3
from runs.contributions.l09_egf import pair, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IrsTwoSignal(Component):
    source = (
        "Assume weak marking at 0.1/T with unit dimer and ATP, "
        "below EGFR trans phosphorylation. Borrow TEK lipid kinase "
        "activity and omit mark removal over the acute pulse."
    )
    receptor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    marking = parameter(0.1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=marking * receptor * idle * atp,
                  per_cycle=[move(1, idle, marked), move(1, atp, adp)], publish_extent=True)
    signal = cycle(rate=path.conversion * complexed * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


class IrsTwoBinding(EffectorBinding):
    source = "Borrow 1/(U T) docking and 2 T residence for one PI3K per marked IRS2."


idle, marked, bound = stocks = tuple(
    cell.stock(cytosol, label, U) for label in ("irs2", "tyrosine_marked_irs2", "irs2_pi3k")
)
parts: tuple[Component, ...] = (
    IrsTwoSignal(receptor=pair, idle=idle, marked=marked, complexed=bound, lipid=pip2,
                 product=pip3, atp=atp_c, adp=adp_c),
    IrsTwoBinding(site=marked, free=free, bound=bound),
    Access(pool=idle).named("free_irs2_access"),
    synthesis(idle, 0 * U / T, source="Optional IRS2 pulse with no ongoing delivery."),
    degradation(idle, 0.05 / T, source="Assume 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in stocks}
