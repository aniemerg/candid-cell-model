"""Count CLUH-associated HADHA precursor output using shared ribosomes.

O75153 mRNA binding IDA 64991, cytoplasm IDA 64999. In mouse hepatocytes
(doi:10.15252/embj.2019102731), Hadha transcripts were observed in
translation-competent CLUH granules preferentially in nutrient-rich
conditions. Borrow the cargo identity and permissive state for this
illustrative human cohort. A granule is a cytosolic association state,
without assuming proximity to mitochondria or successful import.

Consider only translation initiated during residence. Other routes and
message decay are outside this short comparison. Track one effective
binding unit per message and a closed cohort of reusable CLUH. Choose
0.1 U incoming templates and 0.05 U CLUH to make supply limiting.
At 0.1 U free template, association and release compete at 1/T.
Translation retains the shared loading and completion defaults. Products
count newly made precursors without assigning enzyme activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleRecruitment(Component):
    source = "O75153. Lump binding and granule recruitment, preserving template and CLUH counts."
    cluh: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(10 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=association * cluh * message,
        per_cycle=[spend(1, cluh), spend(1, message), form(1, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, cluh), form(1, message)],
    )


cluh = cell.stock(cytosol, "available_cluh", U)
message = cell.stock(cytosol, "hadha_mrna", U)
bound = cell.stock(cytosol, "cluh_hadha_mrna", U)
engaged = cell.stock(cytosol, "cluh_hadha_ribosomes", U)
precursor = cell.stock(cytosol, "hadha_precursor", U)
recruitment = GranuleRecruitment(cluh=cluh, message=message, bound=bound)
translation = tr.Translation(
    message=bound, free=tr.free, engaged=engaged, product=precursor,
).named("translate_cluh_hadha")
parts: tuple[Component, ...] = (recruitment, translation)
start: dict[Stock, Quantity] = {
    cluh: 0.05 * U, message: 0.1 * U, bound: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
