"""ALOX15 turns its own 17(S)-HpDHA into the 16S,17S-epoxide of protectin D1.

Reactome R-HSA-9024881 with its preceding event R-HSA-9020275,
cytosol. PMID 34029049, purified human enzymes: h15-LOX-1 on DHA
has kcat/KM 0.35 per s per uM and KM 6.7 uM, and 0.17 of that
efficiency gives 17S-HpDHA, with 14S-HpDHA at 37%. On 17S-HpDHA it
has kcat/KM 0.75 and KM 2.4 uM, of which 0.41 gives 16S,17S-epoxyDHA
and the rest protectin DX and dihydroxy isomers. 17S-HpDHA lowers
epoxide formation allosterically with Kd 5.9 uM. The alcohol
17S-HDHA is a hundredfold poorer substrate. h12-LOX makes the same
epoxide 55 times less efficiently.

Reactome balances this step with NADP+ and NADPH. The epoxide forms
by hydrogen abstraction and loss of water from the hydroperoxide, so
no pyridine nucleotide is moved here.

Limits. Free DHA, which has no modeled source and is shared with
ALOX12. The ALOX15 pool of l06_alox15, also used for linoleate. And
above all the peroxide: GPX1 with glutathione reduces it to the poor
substrate 17S-HDHA, and the peroxide slows its own epoxidation. Next
use. The epoxide opens to protectin D1 and diol isomers. The
14S-HpDHA that ALOX15 also makes joins the pool that ALOX12 turns
into the maresin epoxide in l10_alox12_maresin.

Supply free DHA and compare epoxide and protectin output while
varying GPX1 or glutathione, and maresin output with and without
ALOX15. Each DHA chain is counted once across acid, peroxides,
alcohol, epoxide and diols. One O2 per oxygenation, none for the
epoxide. Implemented from the equations. No run has exercised this
module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_alox15 import active as alox15, gpx1, gsh, gssg, oxygen
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_alox12_maresin import hpdha as hpdha_14s
from runs.contributions.l11_alox12 import dha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProtectinEpoxideRoute(Component):
    source = (
        "Reactome R-HSA-9024881 and R-HSA-9020275. Tsai et al. 2021 "
        "Biochemistry 60:1741 (PMID 34029049, PMC9007043), purified "
        "human enzymes, Tables 3, 6 and 7 for the values above. "
        "Borrowed: the l11_alox12 scale used by l10_alox12_maresin, "
        "12.6 uM per U and 14 per s per uM equal to 1/(U U T) at unit "
        "O2, so the two lipoxygenases compare as measured. On it the "
        "DHA KM is 0.53 U with limit 0.0133/(U T), and the 17S-HpDHA KM "
        "is 0.19 U with limit 0.0102/(U T), split 0.55 to the epoxide "
        "and 0.45 to second oxygenation. The Kd becomes 0.47 U. "
        "Epoxidation uses no O2 and is written at the unit O2 scale. "
        "Borrowed l06_alox15 GPX1 coefficient 0.15/(U U T). "
        "Assumed: competent iron-loaded enzyme, 0.14 of DHA products as "
        "other isomers, complete allosteric inhibition at saturation, "
        "and 1/T opening that lumps the unidentified protectin D1 "
        "hydrolase with aqueous hydrolysis. Competition between DHA and "
        "linoleate at the site is neglected, so l06_alox15 is unchanged. "
        "Inhibition by 12S-HETE, Kd 2.5 uM, awaits a 12S-HETE stock. "
        "Twice oxygenated products stay in one pool. Their reduction to "
        "protectin DX and dihydroxy isomers is not resolved. "
        "Conjugation of the epoxide with glutathione is not modeled."
    )
    enzyme: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    sibling: Stock = reads_amount(U)
    minor: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    epoxide: Stock = reads_amount(U)
    twice: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(0.0133 / (U * T), nonnegative=True)
    half_acid = parameter(0.53 * U, within=(0.001, 1000))
    main_share = parameter(0.49, nonnegative=True)
    sibling_share = parameter(0.37, nonnegative=True)
    minor_share = parameter(0.14, nonnegative=True)
    epoxidation = parameter(0.0056 / T, nonnegative=True)
    second = parameter(0.0046 / (U * T), nonnegative=True)
    half_peroxide = parameter(0.19 * U, within=(0.001, 1000))
    half_allosteric = parameter(0.47 * U, within=(0.001, 1000))
    removal = parameter(0.15 / (U * U * T), nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    oxygenation = activity * enzyme * gas * acid / (half_acid + acid)
    oxidize = cycle(rate=main_share * oxygenation,
                    per_cycle=[move(1, acid, peroxide), spend(1, gas)], publish_extent=True)
    oxidize_sibling = cycle(rate=sibling_share * oxygenation,
                            per_cycle=[move(1, acid, sibling), spend(1, gas)],
                            publish_extent=True)
    oxidize_minor = cycle(rate=minor_share * oxygenation,
                          per_cycle=[move(1, acid, minor), spend(1, gas)], publish_extent=True)
    dehydrate = cycle(
        rate=epoxidation * enzyme * peroxide
        / ((half_peroxide + peroxide) * (1 + peroxide / half_allosteric)),
        per_cycle=[move(1, peroxide, epoxide)], publish_extent=True)
    oxidize_again = cycle(
        rate=second * enzyme * gas * peroxide / (half_peroxide + peroxide),
        per_cycle=[move(1, peroxide, twice), spend(1, gas)], publish_extent=True)
    reduce = cycle(
        rate=removal * reductase * peroxide * reduced,
        per_cycle=[move(1, peroxide, alcohol), spend(2, reduced), form(1, oxidized)],
        publish_extent=True)
    open_ring = cycle(rate=opening * epoxide, per_cycle=[move(1, epoxide, opened)],
                      publish_extent=True)


hpdha = cell.stock(cytosol, "free_17s_hpdha", U)
minor = cell.stock(cytosol, "alox15_other_hpdha_isomers", U)
hdha = cell.stock(cytosol, "free_17s_hdha", U)
epoxide = cell.stock(cytosol, "epoxy_16s_17s_protectin", U)
twice = cell.stock(cytosol, "twice_oxygenated_17s_dha_products", U)
opened = cell.stock(cytosol, "protectin_d1_and_diol_isomers", U)
# ALOX15 supply and loss stay with l06_alox15. Free DHA keeps its policy
# in l11_alox12. 14S-HpDHA is only formed here.
parts: tuple[Component, ...] = (
    ProtectinEpoxideRoute(enzyme=alox15, gas=oxygen, acid=dha, peroxide=hpdha,
                          sibling=hpdha_14s, minor=minor, alcohol=hdha, epoxide=epoxide,
                          twice=twice, opened=opened, reductase=gpx1, reduced=gsh,
                          oxidized=gssg).named("l10_alox15_protectin_route"),
    Access(pool=hpdha).named("l10_17s_hpdha_access"),
)
start: dict[Stock, Quantity] = {
    hpdha: 0 * U, minor: 0 * U, hdha: 0 * U, epoxide: 0 * U, twice: 0 * U, opened: 0 * U,
}
