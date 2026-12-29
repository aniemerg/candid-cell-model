"""R-HSA-9630967. The second ribosomal oxygenase: RIOX2 hydroxylates a
histidine of RPL27A, on the same 2-oxoglutarate and oxygen as the rest.

l08_ogfod1 already hydroxylates Pro62 of RPS23 in this cell, spending
one 2-oxoglutarate and one oxygen per site and returning succinate and
carbon dioxide. RIOX2 is the histidinyl hydroxylase of the same family
and it was not here. The event's references are PMID 23103944 (Ge et
al., Nat Chem Biol 2012, which reports oxygenase-catalysed ribosome
hydroxylation in prokaryotes and humans) and PMID 29914368. The event
names a histidine residue of RPL27A without a number, and no residue
number is taken here.

Enzyme and form: Fe(II)-loaded RIOX2, read and retained, acting on a
newly available cohort of unmodified RPL27A. As in l08_ogfod1, the
existing ribosomes are not reset and no translation penalty is
assigned to either form, so the modification is counted rather than
given a consequence; what the 2012 work establishes is that the
hydroxylation happens, not what it costs the ribosome.

What limits the step, and what sees the change: 2-oxoglutarate and
molecular oxygen. Both come from pools the cell already shares, the
2-oxoglutarate and succinate of l03_bbox1 and the oxygen of l10_maoa,
so this hydroxylation competes for them with the RPS23 route, with
JMJD4 and with every other 2-oxoglutarate oxygenase here, and each
turn returns one succinate to the same pool. That is the connection:
a second ribosomal oxygenase makes oxygen and 2-oxoglutarate supply,
not enzyme abundance, the thing that decides how much of either
ribosomal protein is modified. The hepatocyte count of 9.93e3 OGFOD1
copies per cell given with the sibling event is of record for that
enzyme, not this one, and no abundance was supplied for RIOX2.

Absorbed or unresolved: the iron and any ascorbate requirement are
absorbed into the active enzyme, as l08_ogfod1 absorbs them;
uncoupled turnover, which would spend 2-oxoglutarate without
modifying a site, is left out for both; the RIOX1 paralogue acting on
RPL8, reported in the same work, is not added, and this cell has an
RPL8 module that could host it. The rate is the 0.5/T hazard at unit
inputs that l08_ogfod1 borrows from JMJD4, with no measured constant
for RIOX2. The substrate cohort is a newly available one with an
optional supply, off by default, so the resting cell is unchanged.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l08_ogfod1 import Rps23Hydroxylation
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rpl27aHydroxylation(Rps23Hydroxylation):
    source = (
        "PMID 23103944 and PMID 29914368 for histidinyl hydroxylation "
        "of RPL27A by RIOX2. The inherited law keeps the l08_ogfod1 "
        "accounting: one oxygen and one 2-oxoglutarate per site, one "
        "succinate and one carbon dioxide returned, the enzyme "
        "retained, and its borrowed 0.5/T hazard at unit inputs, since "
        "no constant is reported for this enzyme. Iron and any "
        "ascorbate are absorbed into the active form."
    )


enzyme = cell.stock(cytosol, "active_riox2", U)
bare = cell.stock(cytosol, "rpl27a_unmodified", U)
modified = cell.stock(cytosol, "rpl27a_hydroxyhistidine", U)
parts: tuple[Component, ...] = (
    Rpl27aHydroxylation(enzyme=enzyme, bare=bare, modified=modified, donor=keto,
                        oxygen=oxygen, product=succinate,
                        gas=gas).named("l05_riox2_rpl27a_hydroxylation"),
    # The site cohort is drawn by this one reaction and by its loss, so
    # it gets the one policy; 2-oxoglutarate, oxygen and succinate keep
    # their owners'.
    Access(pool=bare).named("l05_rpl27a_site_access"),
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced delivery at 1 U, as for OGFOD1."),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T lifetime used for OGFOD1."),
    synthesis(bare, 0 * U / T, source=(
        "Optional cohort of newly made RPL27A awaiting modification, "
        "off by default, as l08_ogfod1 seeds its own."
    )),
    degradation(bare, 0.1 / T, source=(
        "Assume a 10 T lifetime for an unmodified site that is not "
        "assembled, the cell's usual scale."
    )),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, bare: 0 * U, modified: 0 * U}
