"""PKA marks SUFU-held GLI1 and hands it to beta-TrCP.

Reactome R-HSA-5610741 (release 99, ciliary base): PKA catalytic
subunit turns GLI1:SUFU plus ATP into pS-GLI1:SUFU plus ADP. Its
summation is candid: direct phosphorylation of GLI1 (P08151) by PKA
has not been shown. Removing the putative PKA sites stops beta-TrCP
binding and stabilizes GLI1, and PKA inhibitors slow its loss (the
event cites PMID 16705181, 17283082, 16421275 and 19056373). The
residues are not named there, and no rate is given.

Enzyme and form: the active PKA C-alpha equivalents of l03_pkig
stand in for the PRKACA, PRKACB and PRKACG set. The substrate is the
SUFU-held GLI1 of l07_gli1_sufu, a cytosolic stock taken to sample
the ciliary base. One ATP buys one effective mark that stands for
the unresolved sites. The kinase is read and never consumed.

What distinguishes the marked form: only it is captured by the
SCF-beta-TrCP of l09_btrc. Tagging returns the ligase, frees SUFU
for another GLI1 and feeds the tagged stock, proteasome slot and
peptides l12_gli1 already owns. Unmarked SUFU-held GLI1 can still be
released to enter the nucleus. No phosphatase is assigned, so the
mark is not reversed over a pulse.

Silent without cAMP-activated PKA, a SUFU pulse and GLI1. Active SMO
holding PKA in l12_gpr161 lowers the kinase read here. Compare
nuclear GLI1, its intron feedback and PER1 tagging at equal SUFU
across cAMP inputs. Add the marked and ligase-held stocks to the GLI1
and SUFU balances. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pkig import active as pka, adp_c, atp_c
from runs.contributions.l07_gli1_sufu import retained, sufu
from runs.contributions.l09_btrc import active as ligase, donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gli1 import tagged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SufuHeldGliMark(Component):
    source = (
        "R-HSA-5610741. Assumed 0.25/(U U T) at unit kinase and ATP, "
        "borrowed from the PLN Ser16 transfer by the same kinase pool "
        "in l03_pkig. It absorbs the site count, priming order and "
        "any later CK1 or GSK3 steps."
    )
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * held * atp,
                 per_cycle=[move(1, held, marked), move(1, atp, adp)], publish_extent=True)


class MarkedGliRecognition(Component):
    source = (
        "Summation of R-HSA-5610741: beta-TrCP binding needs the "
        "putative PKA sites. Borrow the PER1 values of l09_btrc, "
        "encounter and transfer 1/(U T) each and escape 0.5/T, with "
        "one charged package per commitment. Assume SUFU leaves at "
        "tagging. The phosphate follows the tagged chain."
    )
    ligase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * ligase * pair,
                 per_cycle=[spend(1, ligase), spend(1, pair), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, ligase), form(1, pair)])
    tag = cycle(rate=transfer * bound * package,
                per_cycle=[spend(1, bound), spend(1, package), form(1, ligase),
                           form(1, tagged), form(1, partner)], publish_extent=True)


marked = cell.stock(cytosol, "sufu_gli1_pka_marked", U)
bound = cell.stock(cytosol, "scf_btrc_sufu_gli1_pka_marked", U)
parts: tuple[Component, ...] = (
    SufuHeldGliMark(kinase=pka, held=retained, marked=marked, atp=atp_c,
                    adp=adp_c).named("l09_gli1_pka_mark"),
    MarkedGliRecognition(ligase=ligase, pair=marked, bound=bound, package=donor,
                         tagged=tagged, partner=sufu).named("l09_gli1_pka_btrc"),
    # SCF-beta-TrCP here and NUMB:ITCH in l09_numb_itch_gli1 both draw on the marked pair.
    Access(pool=marked).named("l09_sufu_gli1_pka_marked_access"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, bound: 0 * U}
