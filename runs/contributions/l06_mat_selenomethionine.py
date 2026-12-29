"""R-HSA-2408551, selenomethionine is converted to its
S-adenosylmethionine analogue by MAT. This is the entry step of the
selenium methionine route, and with it the chain this slot built is
complete: dietary selenomethionine is adenosylated here, GNMT transfers
its methyl (l06_gnmt_selenium), AHCY hydrolyses the product
(l06_ahcy_selenium), CTH and SCLY give free selenocysteine
(l10_cth_sec), and SEPHS2 activates reduced selenium for the
selenoprotein machinery (l10_sephs2) beside the selenite route of
l06_selenite_gsh.

What limits the step: the active MAT2A sites of l10_mat2a, shared with
the methionine reaction that makes SAM and inhibited by SAM there; ATP,
which every other reaction of this cell draws on; and the
selenomethionine itself, which arrives at a rate that is zero by
default. How the product is used next: the analogue is the methyl donor
GNMT uses in l06_gnmt_selenium, so the selenium that enters as an amino
acid leaves as a methyl donation and then as selenocysteine. One
phosphate and one pyrophosphate per activation, as for methionine.

MAT1A, the liver isoform Reactome names, has no stock here, so the
MAT2A sites stand for it; that substitution and the assumption that the
enzyme treats selenomethionine like methionine are the replaceable parts.
The inlet here replaces the ones in the two modules downstream: switch
on one of the three, not several, or the same selenium is counted twice.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_gnmt_selenium import donor as analogue
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_mat2a import active
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelenoMethionineActivation(Component):
    source = (
        "R-HSA-2408551 with PMID 2339986 as its reference and MAT1A as "
        "the listed catalyst, as recalled and not re-read here: "
        "methionine adenosyltransferase accepts selenomethionine, "
        "which is how it enters the methionine cycle. No selenium "
        "kinetics are taken from it. Borrowed unchanged from the "
        "methionine reaction in l10_mat2a: 1/T maximal turnover per "
        "site, unit substrate midpoints, the 4 U noncompetitive SAM "
        "inhibition and one phosphate plus one pyrophosphate per "
        "activation. Assumed: the sulfur SAM pool still sets that "
        "feedback, since the selenium analogue is not known to inhibit "
        "the enzyme, and the nuclear MAT2A sites stand for the liver "
        "MAT1A the event names, which this cell does not have."
    )
    sites: Stock = reads_amount(U)
    seleno: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    intake = parameter(0 * U / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    feedback = parameter(4 * U, within=(0.001, 1000))
    enter = flow(source=external("dietary_selenomethionine"), target=seleno, rate=intake,
                 publish_total=True)
    activate = cycle(
        rate=turnover * sites * seleno / (1 * U + seleno) * atp / (1 * U + atp)
             * feedback / (feedback + sam),
        per_cycle=[spend(1, seleno), spend(1, atp), form(1, product), form(1, pi), form(1, ppi)],
        publish_extent=True,
    )


# Owned here: free selenomethionine. The MAT2A sites keep their owner
# (l10_mat2a), the selenium SAM analogue keeps l06_gnmt_selenium with its
# policy there, and SAM, ATP, phosphate and pyrophosphate keep theirs.
seleno = cell.stock(cytosol, "selenomethionine", U)
parts: tuple[Component, ...] = (
    SelenoMethionineActivation(sites=active, seleno=seleno, atp=atp_c, product=analogue, sam=sam,
                               pi=phosphate_c, ppi=ppi).named("l06_mat_selenomethionine_activation"),
    Access(pool=seleno).named("l06_selenomethionine_access"),
)
start: dict[Stock, Quantity] = {seleno: 0 * U}
