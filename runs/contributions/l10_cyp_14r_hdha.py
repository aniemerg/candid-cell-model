"""R-HSA-9027043. A CYP route makes the 14(R) alcohol, not the 14(S).

l10_alox12_maresin takes free DHA to 14(S)-HpDHA with 12-lipoxygenase and
on to the 13S,14S-epoxide and maresin 2, with GPX1 reducing the peroxide
to 14(S)-HDHA. This is the other hydroxylation of the same acid: a
cytochrome P450 monooxygenase puts the hydroxyl on C14 in the R
configuration, with no peroxide intermediate at all.

Enzyme and form: Reactome's catalyst is a set, "monooxygenase activity of
CYP1A2,2C8,2C9,2D6,2E1,3A4", and its own summation says there is no data
on which of them does this physiologically, so one pooled cohort stands
for the set here rather than six named enzymes with invented shares. The
molecular form that changes is the stereochemistry of the product:
14(R)-HDHA is the precursor of the maresin-like mediator MaR-L2, a
separate branch from the 14(S) series, and it is reached without the
hydroperoxide that gates the ALOX12 route allosterically.

What another component sees. This route draws on three shared pools and
competes at each. The free DHA is the pool l11_alox12 owns and reads as
the competing substrate of the 12-LOX site, so CYP hydroxylation lowers
14(S)-HpDHA, maresin 2 and, through that same site term, raises
arachidonate oxygenation to 12(S)-HPETE. The NADPH is the cytosolic pool
TXNRD1 (l05_txnrd1) and glutathione reductase (l06_gsr) spend, so the
monooxygenase competes with both reductant systems, and with the
glutaredoxin arm of ribonucleotide reduction behind them. Oxygen is the
shared cytosolic pool. Free DHA and NADPH both start empty in their owner
modules, so this route, like the ALOX12 one, is a conditional pulse.

The step from 14(R)-HDHA to MaR-L2 is R-HSA-9027033 and is not wired
here, so the alcohol is a tracked product with no consumer yet; its
allocation policy is set below for whoever adds that step.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_alox15 import oxygen
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_alox12 import dha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CypHydroxylation(Component):
    source = (
        "Measured: Reactome R-HSA-9027043 gives the material balance, DHA "
        "with H+, NADPH and O2 in and 14(R)-HDHA with H2O and NADP+ out, "
        "one of each, and names the catalyst set CYP1A2, 2C8, 2C9, 2D6, "
        "2E1 and 3A4 at the endoplasmic reticulum membrane. Hong et al. "
        "2014 Chem Biol 21:1318 (PMID 25200603), human leukocytes and "
        "platelets with a mixture of those human CYPs, formed 14(R)-HDHA "
        "and showed that CYP inhibition diminishes it, which is what "
        "establishes CYP as the source of the 14(R) configuration; they "
        "also report that the same mixture makes 14(S)-HDHA, but far less "
        "than 12-lipoxygenase does, and 22-HDHA by omega-oxidation. "
        "Borrowed: the free DHA pool with its start and policy from "
        "l11_alox12, the shared cytosolic oxygen, and the NADPH and NADP+ "
        "of l05_txnrd1. "
        "Assumed: one pooled cohort for the six isoforms, since the source "
        "states that which of them acts physiologically is unknown, so the "
        "amount absorbs the whole set and no isoform share is invented; "
        "1/T maximal turnover and 1 U midpoints in all three substrates, "
        "the placeholder scale this cell uses for enzymes without "
        "transferred kinetics, none being taken from Hong et al.; and "
        "saturable rather than first-order dependence on each, which keeps "
        "the rate from dividing by a pool that can be empty. "
        "Not represented: the minor 14(S)-HDHA and the 22-HDHA the same "
        "mixture makes. Leaving them out understates how much DHA this "
        "cohort consumes; they are products of the same enzymes and the "
        "first thing to add. Water and protons are buffered, as elsewhere "
        "in this cell, so the second oxygen atom of the O2 consumed leaves "
        "in untracked water. Reactome places the catalyst at the ER "
        "membrane while its substrate and products are cytosolic; this "
        "cell keeps one cytosolic handle per species and does the same for "
        "the enzyme, which collapses that distinction. The enzyme is "
        "retained."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half_acid = parameter(1 * U, within=(0.001, 1000))
    half_gas = parameter(1 * U, within=(0.001, 1000))
    half_donor = parameter(1 * U, within=(0.001, 1000))
    hydroxylate = cycle(
        rate=turnover * enzyme * acid * gas * donor
        / ((half_acid + acid) * (half_gas + gas) * (half_donor + donor)),
        per_cycle=[move(1, acid, alcohol), spend(1, gas), move(1, donor, spent)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "er_dha_hydroxylating_cyps", U)
alcohol = cell.stock(cytosol, "free_14r_hdha", U)
# The pools this reads from elsewhere each keep one policy with their owners:
# free DHA in l11_alox12, cytosolic NADPH in l05_spr and oxygen in its own
# users. NADP+ is only formed. The 14(R) alcohol has no consumer until
# R-HSA-9027033 is wired, and its policy is set here, where it is declared, so
# that step needs no edit to this file.
parts: tuple[Component, ...] = (
    CypHydroxylation(enzyme=enzyme, acid=dha, alcohol=alcohol, gas=oxygen, donor=nadph,
                     spent=nadp).named("l10_cyp_dha_14r_hydroxylation"),
    Access(pool=alcohol).named("l10_free_14r_hdha_access"),
    synthesis(enzyme, 0.05 * U / T, source=(
        "Assumed: effective supply holding the pooled cohort at 1 U against the "
        "loss below. Lumps translation, ER insertion and heme loading for six "
        "isoforms, which this cell models for none of them; hepatocyte copy "
        "numbers exist for several CYPs but cannot say what fraction is "
        "competent for this reaction, so none is scaled to U. Unlike the ALOX12 "
        "and GPX1 cohorts this is supplied rather than pulsed, because the "
        "substrate pools already gate the route to zero on their own."
    )),
    degradation(enzyme, 0.05 / T, source=(
        "Assumed: 20 T mean lifetime, the illustrative figure this cell uses for "
        "membrane lipid enzymes in l03_mtmr6 and l11_inpp4a. No measured CYP "
        "half-life is transferred."
    )),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, alcohol: 0 * U}
