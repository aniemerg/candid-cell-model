"""Conditional TOMT-assisted delivery to the TMC1 hair bundle cohort.

Q8WZ04. Mouse cochlear hair cells (PMID 28504928) and zebrafish
(PMC5462536) support TMC delivery independently of methyl transfer.
Borrow that trafficking role for a human hair-cell scenario. No SAM
or dopamine charge. Represent the somatic membrane traffic compartment
on the cytosol interface, using channel equivalents with accessory
assembly implicit. TOMT remains in the cell body.

Start with intracellular cargo instead of already delivered channels.
Only the l01_tmc1 drive can open the delivered cohort and admit Ca and K.
Count cargo plus closed and open TMC1, allowing existing closed-state
turnover. No automatic opening of the separate TMC2 pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_tmc1 import closed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tmc1Traffic(Component):
    source = (
        "PMID 28504928. Assume limiting TOMT with buffered downstream "
        "transport, half occupancy at 1 U cargo and maximal delivery "
        "0.5/T per TOMT unit, slower than the assumed 1/T channel closure."
    )
    tomt: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    deliver = flow(source=cargo, target=bundle, rate=turnover * tomt * cargo / (half + cargo),
                   publish_total=True)


tomt = cell.stock(cytosol, "hair_cell_somatic_tomt", U)
cargo = cell.stock(cytosol, "somatic_tmc1_channel_equivalents", U)
parts: tuple[Component, ...] = (
    Tmc1Traffic(tomt=tomt, cargo=cargo, bundle=closed),
    synthesis(tomt, 0 * U / T, source="Optional pulse of trafficking-competent TOMT."),
    degradation(tomt, 0.1 / T, source="Borrow the TMC1 closed channel lifetime."),
)
start: dict[Stock, Quantity] = {tomt: 0 * U, cargo: 0 * U}
