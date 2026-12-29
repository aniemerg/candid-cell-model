"""GP-P35914-0004419. A disulfide between its two chains slows HMGCL.

PMID 12464283 (Tuinstra 2002, abstract read; purified human HMG-CoA
lyase that keeps its mitochondrial signal sequence): dithiothreitol
raises activity eightfold, the C323S mutant barely responds, diamide
links the two chains through a disulfide that needs Cys323, and both
the mitochondrial and the peroxisomal enzyme are dimers. The switch
was measured on the unprocessed form. Using it for the matrix enzyme
is an extension, on the shared cysteine and shared dimer.

l06_auh cleaves HMG-CoA with one fixed HMGCL cohort, counted here as
dimers. Now matrix GSSG links a dimer and leaves two GSH, and two GSH
open it again and leave one GSSG. A linked dimer keeps an eighth of
the activity on the same HMG-CoA.

Another component sees ketogenesis from fat (l03_hmgcs2) and the last
step of leucine breakdown (l03_methylcrotonyl, l06_auh) slow when
matrix glutathione is oxidized, as GPX1 use or low NADPH at GSR would
do, and HMG-CoA back up toward AUH. Acetyl-CoA and acetoacetate output
fall together. Matrix glutathione starts empty in l02_glrx2, so the
default cell is unchanged until it is supplied. HMGCL dimers are
counted open plus linked. GSH plus twice GSSG changes only by twice
the linked dimers. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_glrx2 import oxidized as gssg, reduced as gsh
from runs.contributions.l03_pdk4 import acetyl_coa
from runs.contributions.l06_auh import acetoacetate, hmg, hmgcl, hmgcl_loss
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class InterchainSwitch(Component):
    source = (
        "PMID 12464283 gives the eightfold span and the cysteine. The "
        "rates are assumed: 0.1/(U T) linking by GSSG and 0.1/(U^2 T) "
        "opening by GSH, so half the dimers are linked when GSSG equals "
        "GSH squared over 1 U. No redox potential was read for this "
        "disulfide. The linked rate is an eighth of the 1/(U T) dilute "
        "cleavage of l06_auh."
    )
    opened: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    gssg: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    hmg: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    linking = parameter(0.1 / (U * T), nonnegative=True)
    opening = parameter(0.1 / (U * U * T), nonnegative=True)
    residual = parameter(0.125 / (U * T), nonnegative=True)
    link = cycle(rate=linking * opened * gssg,
                 per_cycle=[move(1, opened, linked), spend(1, gssg), form(2, gsh)], publish_extent=True)
    unlink = cycle(rate=opening * linked * gsh * gsh,
                   per_cycle=[move(1, linked, opened), spend(2, gsh), form(1, gssg)], publish_extent=True)
    split = cycle(rate=residual * linked * hmg,
                  per_cycle=[spend(1, hmg), form(1, acetyl), form(1, ketone)], publish_extent=True)


linked = cell.stock(matrix, "hmgcl_cys323_linked_dimer", U)
parts: tuple[Component, ...] = (
    InterchainSwitch(opened=hmgcl, linked=linked, gssg=gssg, gsh=gsh, hmg=hmg,
                     acetyl=acetyl_coa, ketone=acetoacetate).named("l03_hmgcl_interchain_switch"),
    Access(pool=linked).named("l03_linked_hmgcl_access"),
    degradation(linked, hmgcl_loss, source="Retire linked HMGCL at the open rate."),
)
# GSSG keeps its policy in l03_gsr_nadh, GSH in l01_sqor and open HMGCL
# and HMG-CoA theirs in l06_auh. Illustrative: supply matrix GSH, vary
# GSR and compare acetoacetate at equal HMG-CoA input.
start: dict[Stock, Quantity] = {linked: 0 * U}
