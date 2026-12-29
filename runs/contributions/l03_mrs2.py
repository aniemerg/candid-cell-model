"""UP-Q9HD23. MRS2 lets magnesium into the matrix.

UniProt Q9HD23 function: a magnesium transporter that mediates the
influx of magnesium into the mitochondrial matrix and regulates
magnesium metabolism, with GO:0015095 and GO:0045016 both IMP from
PMID 11401429 and Reactome event R-HSA-5336466.

Matrix free magnesium of l03_pdpr is read by PDP1 dephosphorylation of
PDC, taken up by NT5M site metalation in l03_nt5m, by the MPP zinc
exchange of l03_mpp_zinc through its competing metal, and by every
matrix kinase and nucleotide step that buffers it, but nothing
supplied it: the pool starts at 1 U and only falls. The cytosolic pool
of l07_slc41a1, which SLC41A1 exchanges and SLC25A24 draws on, had no
route into the matrix either.

Here MRS2 carries magnesium inward down the electrical gradient of
l10_respiration, which the carrier uses and does not conserve, so the
influx competes with ATP synthesis, calcium uptake and the zinc and
potassium carriers for drive. Another component sees PDP1, and so PDC
activity and acetyl-CoA, follow cytosolic magnesium supply, while
NT5M loading and the apo MPP pool answer to the same influx.

Limits. The entry is written as electrophoretic uniport, with two
drive equivalents per divalent ion as the calcium and zinc carriers of
this cell use, and no counter-substrate. Human MRS2 gating by matrix
magnesium, reported for the channel, is not resolved: a rising matrix
pool slows entry here only through the pool term itself. The rate is
assumed on this cell's scale, not measured. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdpr import mg as inside
from runs.contributions.l07_slc41a1 import mg_in as outside
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MagnesiumEntry(Component):
    source = (
        "PMID 11401429 for the direction and the matrix destination; no "
        "rate is taken from it. Assume 0.5/(U^2 T) at unit carrier, ion "
        "and drive, the electroneutral-exchange scale that LETM1 and "
        "the ZnT9 of l03_slc30a9 share, and two monovalent drive "
        "equivalents per divalent ion in the same purely electrical "
        "approximation the uniporter of l03_uniporter uses. No proton "
        "leg and no absolute membrane voltage are inferred."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    permeability = parameter(0.5 / (U * U * T), nonnegative=True)
    enter = cycle(
        rate=permeability * carrier * outside * drive,
        per_cycle=[spend(1, outside), spend(2, drive), form(1, inside)],
        publish_extent=True,
    )


active = cell.stock(matrix, "inner_membrane_mrs2", U)
parts: tuple[Component, ...] = (
    MagnesiumEntry(carrier=active, outside=outside, inside=inside,
                   drive=gradient).named("l03_mrs2_magnesium_entry"),
    Access(pool=active).named("l03_mrs2_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced insertion at 1 U competent carrier."),
    degradation(active, 0.05 / T, source="Borrow the 20 T inner membrane carrier lifetime of l03_slc25a20."),
)
# Cytosolic magnesium keeps its policy in l03_slc25a24, matrix magnesium
# its own in l03_pdpr and the gradient its share in l03_uniporter.
# Illustrative: raise cytosolic magnesium and compare PDC activation
# with ATP output.
start: dict[Stock, Quantity] = {active: 1 * U}
