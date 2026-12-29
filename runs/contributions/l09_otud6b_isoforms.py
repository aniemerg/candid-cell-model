"""Two OTUD6B isoforms push cap-dependent initiation in opposite directions.

Q8N6M0, PMID 27864334 (PMC5290186), human lung cancer lines with checks in
WI38 fibroblasts and HaCaT keratinocytes. OTUD6B precipitates with eIF4G,
eIF4A, eIF4B and eIF4E. Depleting it leaves more initiation factor on eIF4F
and raises labeled amino acid incorporation by 25-30%. Isoform 1 lowers
that incorporation, isoform 2 nearly doubles it on overexpression, and
isoform 2 promotes cyclin D1 translation. Both effects need the catalytic
cysteine. The ubiquitinated targets are not identified and seem to differ.

Keep two cytosolic stocks. Isoform 1 takes the assembled eIF4F apart on the
capped H1-0 message of l04_eif4f and returns eIF4G and eIF4A for MAP1B and
other caps. Isoform 2 adds a second start route on the CCND1 message of
l04_hhex, whose product pairs with CDK4 in l02_cdk4_release. Both routes
draw on the common ribosomes. Neither isoform is used up.

The nuclear G1/S OTUD6B of l09_otud6b acts on LIN28B and stays separate.
Compare the 3.9 and 1.3 isoform ratios at a matched CCND1 export pulse,
which is absent by default. Follow new cyclin D1, active CDK4 pairs and
free eIF4G. The paper's MYC stability effect is left out. Implemented,
not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l04_eif4f as cap4f, l04_hhex as ccnd1, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ScaffoldRemoval(Component):
    source = (
        "PMID 27864334 for direction. Choose 0.5/(U T) from the 25-30% gain "
        "on depletion. H1-0 eIF4F leaves by loading at 1/T with unit ATP "
        "and ribosomes and by 0.5/T release, so 0.4/T more exit at 0.8 U "
        "isoform 1 cuts starts by about that share. This transfers a "
        "whole-cell result to one message. The unknown ubiquitinated "
        "target and its reconjugation are absorbed in the rate."
    )
    isoform: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    dismantle = cycle(
        rate=activity * isoform * complete,
        per_cycle=[move(1, complete, capped), form(1, scaffold), form(1, enzyme)],
        publish_extent=True,
    )


class AssistedStart(Component):
    source = (
        "PMID 27864334 for cyclin D1 as target and for direction. Let "
        "saturating isoform 2 match the basal 1/(U T) loading of "
        "translation.Translation, so it at most doubles starts, as total "
        "synthesis nearly doubled on overexpression. Assume half response "
        "at 0.5 U, above the resting amount. No binding constant exists."
    )
    isoform: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    start_more = flow(source=free, target=engaged,
                      rate=loading * isoform / (half + isoform) * message * free,
                      publish_total=True)


# The mRNA ratio in normal bronchial and small airway cells averages 3.9
# (1.3 in the cancer lines). Use it as a protein ratio with 1 U in total.
long_form = cell.stock(cytosol, "otud6b_isoform_1", U)
short_form = cell.stock(cytosol, "otud6b_isoform_2", U)
amounts = {long_form: 0.8 * U, short_form: 0.2 * U}
parts: tuple[Component, ...] = (
    ScaffoldRemoval(isoform=long_form, complete=cap4f.complete, capped=cap4f.host.template,
                    scaffold=cap4f.cap.scaffold,
                    enzyme=cap4f.helicase.active).named("l09_otud6b1_eif4f_release"),
    AssistedStart(isoform=short_form, message=ccnd1.message, free=tr.free,
                  engaged=ccnd1.engaged).named("l09_otud6b2_ccnd1_start"),
    *(synthesis(s, 0.1 * amount / T, source="Assume supply that balances loss at the starting amount.")
      for s, amount in amounts.items()),
    *(degradation(s, 0.1 / T, source="Borrow the 10 T lifetime of l09_otud6b.") for s in amounts),
)
start: dict[Stock, Quantity] = dict(amounts)
