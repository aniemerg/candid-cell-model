"""Cytosolic inosine-directed hydrolysis competes with template reuse.

Q8N8Q3 GO:0016891 and GO:0000287. Human ENDOV cleaves an inosine RNA
substrate modeled on GABRA3 (PMID 23912683). Track only supplied host
messages with one accessible susceptible site. No susceptibility inferred
for ordinary transcripts. Human enzyme assays (PMID 27573237) support
inhibition by ATP. Model half-inhibition at the initial 1 U ATP level,
without converting U to molarity. Hydrolysis consumes no nucleotide.
Magnesium and water are buffered. Retain one fragment of each kind
per cut. No further initiation on fragments. Committed ribosomes finish
as in the common translation approximation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l10_exchange as energy, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InosineCleavage(Component):
    source = "Q8N8Q3. Uninhibited unit-pool cleavage competes with unit initiation per T."
    enzyme: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    cut = cycle(
        rate=activity * enzyme * message / (1 + inhibition * atp),
        per_cycle=[spend(1, message), form(1, upstream), form(1, downstream)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_endov", U)
message = cell.stock(cytosol, "inosine_accessible_mrna", U)
left = cell.stock(cytosol, "endov_upstream", U)
right = cell.stock(cytosol, "endov_downstream_5p", U)
engaged = cell.stock(cytosol, "inosine_template_ribosomes", U)
product = cell.stock(cytosol, "inosine_template_products", U)
cleavage = InosineCleavage(
    enzyme=active, message=message, upstream=left, downstream=right, atp=energy.atp_c,
)
translate = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=product,
).named("translate_inosine_cohort")
parts: tuple[Component, ...] = (
    cleavage, translate,
    synthesis(active, 0.1 * U / T, source="Assumed effective cytosolic ENDOV supply."),
    degradation(active, 0.1 / T, source="Assume slow 10 T replacement."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, message: 0 * U, left: 0 * U, right: 0 * U, engaged: 0 * U, product: 0 * U,
}


# Human ENDOV (UniProtKB Q8N8Q3, GO:0005737 cytoplasm, IDA, PMID 23139746) supplies
# InosineCleavage.
# Human endonuclease V is reported as a monomer. Consider the cytoplasmic enzyme acting on an
# accessible inosine in an RNA substrate. PMID 23912683, 23912718 and 25195743.
# Each mature chain provides one assumed cleavage site. RNA susceptibility remains substrate
# specific. Assume one cytosolic maturation delay before use.
# Human Protein Atlas hepatocytes, ENSG00000173818, 16 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 282/400 T from the UniProt chain length. Select ENDOV in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "ENDOV", active, location="cytosol", route="fold",
    resident=True, residues=282, ncpm=16.0, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
