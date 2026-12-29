"""R-HSA-6809565. The soluble arm MTMR7 was given in name only.

l10_mtmr7 records both halves of what is missing in its own note: "PMID
12890864 supports mouse MTMR7 turnover of PI3P and a soluble inositol
bisphosphate", of which only the lipid arm is wired, and "Omit MTMR9
stimulation observed on the soluble substrate". This event is that
soluble arm, and its catalyst is the complex, not MTMR7 alone.

Enzyme and form: MTMR7 with MTMR9 bound. The adaptor is the one pool
l06b_mtmr9_partner declares, already shared by MTMR6 and MTMR8, and that
module's own note names MTMR7 as the third partner whose arrival would
raise the solved supply. So forming this complex lowers the other two:
less MTMR6:MTMR9 and MTMR8:MTMR9 means less late endosomal PI5P for the
PIP4Ks. The membrane-accessible MTMR7 cohort of l10_mtmr7 is a separate
thing and is left alone; MTMR9 stimulation of that lipid arm stays
unrepresented.

Downstream: the I(1)P this makes is the pool IMPA1 (l10_impa1) hydrolyses
to free inositol, so the soluble arm feeds inositol recycling rather than
the lipid balance. The substrate and the product pools are both already
here. l10_ip34 declares the I(1,3)P2, makes it by diverting the
I(1,3,4)P3 of l10_itpk1_branch through INPP4A, and already clears it to
I(1)P with the weak soluble activity of MTM1, so this adds the catalyst
Reactome names for that conversion rather than the conversion. The two
enzymes now compete for one I(1,3)P2, which is why that pool gains an
allocation policy in its owner.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06b_mtmr9_partner import PartnerBinding, mtmr9
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_impa1 import mono
from runs.contributions.l10_ip34 import alternative as bis
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleBisphosphatase(Component):
    source = (
        "Measured: Reactome R-HSA-6809565, 'I(1,3)P2 is dephosphorylated "
        "into I1P by MTMR7:MTMR9', with MTMR7 (Q9Y216) as the catalyst "
        "group and the complex, not the free phosphatase, as the catalyst. "
        "Mochizuki and Majerus 2003 Proc Natl Acad Sci USA 100:9768 (PMID "
        "12890864) characterized mouse MTMR7 and its binding partner "
        "MTMR9, reporting activity on a soluble inositol bisphosphate as "
        "well as on PI3P, and stimulation by MTMR9 on the soluble "
        "substrate; it is also the work l06b_mtmr8_mtmr9 cites for MTMR9 "
        "being the partner of all three phosphatases. "
        "Borrowed: the 0.2/(U T) dilute hazard from the lipid arm of "
        "l10_mtmr7, so the two arms of one enzyme start on one scale, and "
        "the I(1)P product pool from l10_impa1. "
        "Assumed: that scale again, the species of the measured substrate, "
        "and that only the complex is active. The cited work is on mouse "
        "protein and reports stimulation by MTMR9 rather than a "
        "requirement, so giving the free phosphatase no soluble branch is "
        "the stronger reading of 'stimulation' and the first thing to "
        "relax; l06b_mtmr8_mtmr9 took the other course for MTMR8 and gave "
        "its free form a fifth of the complex's turnover. The paper does "
        "not resolve which bisphosphate isomer, so Reactome's I(1,3)P2 is "
        "taken as given. The complex is retained and one phosphate leaves "
        "per product, so phosphates are counted once."
    )
    complex_: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * complex_ * substrate,
        per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True,
    )


mtmr7 = cell.stock(cytosol, "free_mtmr7", U)
assembled = cell.stock(cytosol, "cytosolic_mtmr7_mtmr9", U)
# One policy each for the pools this module declares and contests: free MTMR7
# is drawn by assembly and by its own loss, and the complex by dissociation,
# by its own loss and by catalysis. The shared adaptor keeps its single policy
# and its single solved supply in l06b_mtmr9_partner, whose note asks that a
# third partner raise that rate; it has been raised there from 0.15 to
# 0.20 U/T. The I(1,3)P2 this hydrolyses is now drawn by MTM1 in l10_ip34 and
# by the complex here, so it gains its one policy in its owner, that module.
# I(1)P is only formed here and keeps its own arrangements in l10_impa1.
parts: tuple[Component, ...] = (
    PartnerBinding(phosphatase=mtmr7, adaptor=mtmr9,
                   held=assembled).named("l10_mtmr7_mtmr9_binding"),
    SolubleBisphosphatase(complex_=assembled, substrate=bis, product=mono,
                          pi=phosphate_c).named("l10_mtmr7_mtmr9_ip2_hydrolysis"),
    Access(pool=mtmr7).named("l10_free_mtmr7_access"),
    Access(pool=assembled).named("l10_mtmr7_mtmr9_access"),
    synthesis(mtmr7, 0.11 * U / T, source=(
        "Solved from the balance, not measured, exactly as the MTMR6 and MTMR8 "
        "arms solve theirs in l06b_mtmr9_partner and l06b_mtmr8_mtmr9: with the "
        "loss below and the assembly above this holds the complex near 1 U, the "
        "amount those two cohorts sit at, so the three partners are comparable. "
        "This is the soluble cohort; the membrane-accessible MTMR7 of l10_mtmr7 "
        "keeps its own optional supply and loss there, and nothing here touches "
        "them, so neither cohort has two births."
    )),
    degradation(mtmr7, 0.2 / T, source=(
        "Borrow the 5 T unpartnered lifetime assumed for free MTMR6 in "
        "l06b_mtmr9_partner. PMID 19038970 measured stabilisation of MTMR6 by "
        "MTMR9 but no rate, and no such measurement exists here for MTMR7."
    )),
    degradation(assembled, 0.05 / T, source=(
        "Borrow the 20 T assembled lifetime l03_mtmr6 and l09_mtmr8 keep for "
        "their complexes. Retirement of this complex has its one owner here, "
        "where it is declared; the subunits are not returned on retirement, as "
        "in those modules."
    )),
)
start: dict[Stock, Quantity] = {mtmr7: 0.3 * U, assembled: 0 * U}
