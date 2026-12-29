"""OPM-P05019-P53396. At matched citrate compare acetyl-CoA
delivery across IGF1R pulses with other AKT inputs held fixed.
Count unmarked and marked subunits alongside KLHL25 clients.
Each mark consumes an ATP distinct from the ATP spent per split.
Short pulse without reversal or KLHL25 capture of the new form.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_acly import acly, atp_c, adp_c, phosphate_c, coa, donor, oaa, citrate_c
from runs.contributions.l11_ins_ptpn1 import InsulinPhosphataseFeedback, akt
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AclyMark(InsulinPhosphataseFeedback):
    source = (
        "PMC5951756 IGF1-responsive ACLY S455. IGF1 is a ligand. "
        "Use existing IGF1R to IRS1 to PI3K to AKT1 as one possible "
        "route, not a requirement for IRS1. PMC9686385 supports AKT "
        "as kinase. Borrow 1/(U² T) AKT transfer from PTP1B."
    )


class MarkedAcly(Component):
    source = (
        "PMID 10653665 recombinant human ACLY after PKA phosphorylation "
        "had sixfold Vmax increase. Do not assign that tetramer gain "
        "to individual chains. Assume modest 1.5-fold activation in a "
        "low sugar phosphate pulse with l10_acly midpoints unchanged. "
        "Compare 1/T for no gain given context dependence (PMC9686385)."
    )
    enzyme: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1.5 / T, nonnegative=True)
    split = cycle(
        rate=turnover * enzyme * citrate / (0.738 * U + citrate)
        * carrier / (1 * U + carrier) * atp / (1 * U + atp),
        per_cycle=[spend(1, citrate), form(1, keto), move(1, carrier, acetyl),
                   move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


marked = cell.stock(cytosol, "acly_ps455", U)
parts: tuple[Component, ...] = (
    AclyMark(kinase=akt, plain=acly, modified=marked, donor=atp_c, spent=adp_c),
    MarkedAcly(enzyme=marked, citrate=citrate_c, carrier=coa, acetyl=donor, keto=oaa,
               atp=atp_c, adp=adp_c, pi=phosphate_c),
    degradation(marked, 0.1 / T, source="Borrow basal ACLY mean 10 T lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
