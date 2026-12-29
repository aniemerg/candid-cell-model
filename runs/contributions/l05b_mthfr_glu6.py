"""R-HSA-200676. MTHFR on the polyglutamate: the hexaglutamate
methylene-THF that MTHFD1 oxidizes can be reduced instead, and the two
now compete for it.

Reactome runs this reduction on polyglutamylated folate, 5,10-methylene-
THFPG to 5-methyl-THFPG, and this cell has the long-tail arm already:
l10_dhf_tail builds THF-Glu6 through FPGS and lets SHMT1 load a serine
carbon onto it as methylene-THF-Glu6, and l10b_mthfd1_glu6 oxidizes that
same species with MTHFD1. The reduction was missing, so the
hexaglutamate had only one fate. MTHFR itself is here too, in l01_mthfr,
which owns the enzyme, partitions the monoglutamate pool against TYMS,
and is regulated by the T34 mark in l07_mthfr_t34; this module reads
that same enzyme cohort without occupying it and adds no second supply.

Which free partner becomes limiting, and who sees it. Methylene-THF-Glu6.
It is the pool l10_dhf_tail owns and already shares under the one policy
there, so every unit reduced here is a unit the MTHFD1 dehydrogenase in
l10b_mthfd1_glu6 does not oxidize toward the formyl donor for GART, and
the balance between the two now depends on MTHFR and NADPH rather than on
MTHFD1 alone. NADPH is the second contested partner: it is the pool
l05_txnrd1 owns under the rule l05_spr holds for it, shared with
thioredoxin reduction, the pterin route and the aldo-keto reductases, so
this reduction competes with them for reducing power. Both of those
competitions are the answer to what the changed form costs.

What the changed form can and cannot do here. Nothing yet, and that is
the point worth stating plainly. 5-methyl-THF is a one-way product: only
methionine synthase releases its methyl group, and the polyglutamate
reaction of MTR is a separate Reactome event left to its author, while
l10_mtr runs on the monoglutamate. So the hexaglutamate methyl pool
declared here accumulates, which is the methyl trap in its literal form.
No deglutamylation to the monoglutamate pool is asserted, because that
would be a different enzyme and a different event; the trap is left
visible rather than quietly drained.

Assumed. Everything quantitative. PMID 7726158, the event's reference,
and the human enzyme literature establish the reaction and its NADPH
dependence, not a turnover number in these units, and the affinity
advantage polyglutamylation gives is not quantified here. The 1/(U U T)
low-load form at unit enzyme and unit substrates is borrowed from the
monoglutamate partition in l01_mthfr so that the two chain lengths run on
one scale, with no preference asserted between them: if anything the long
tail is the better substrate, so this is conservative. The enzyme is read
and retained, so no enzyme-substrate complex is counted and the T34 mark
in l07_mthfr_t34, which withdraws enzyme from the unmarked pool, is felt
here only through that pool's amount. One NADPH to NADP+ per methyl
group, with protons buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mthfr import mthfr
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l10_dhf_tail import methylene6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PolyglutamateReduction(Component):
    source = (
        "R-HSA-200676 with PMID 7726158: the MTHFR dimer reduces "
        "5,10-methylene-THFPG to 5-methyl-THFPG using NADPH. Borrowed "
        "from l01_mthfr, the owner of this enzyme: its low-load "
        "1/(U U T) form at unit enzyme and substrate, so the "
        "monoglutamate and hexaglutamate reductions share one scale. "
        "Assumed: no kinetic preference between chain lengths, which is "
        "conservative since polyglutamylation generally raises affinity; "
        "one NADPH per methyl group; and an enzyme that is read and "
        "retained rather than occupied, so no complex is counted. "
        "Irreversible as written, which matches the physiological "
        "direction. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce_tail = cycle(
        rate=activity * enzyme * substrate * donor,
        per_cycle=[move(1, substrate, product), move(1, donor, spent)],
        publish_extent=True,
    )


# Declared and owned here: only the hexaglutamate methyl product. The
# enzyme keeps its owner (l01_mthfr, with its supply, loss and the T34
# regulation in l07_mthfr_t34), the hexaglutamate substrate l10_dhf_tail
# with its existing policy, and NADPH and NADP+ l05_txnrd1 under the rule
# l05_spr holds. Nothing draws on the pool declared here, so it needs no
# policy of its own.
methyl6 = cell.stock(cytosol, "methyl_thf_glu6", U)
parts: tuple[Component, ...] = (
    PolyglutamateReduction(enzyme=mthfr, substrate=methylene6, product=methyl6,
                           donor=nadph, spent=nadp).named("l05b_mthfr_glu6_reduction"),
)
# Load the long tail through FPGS and SHMT1 in l10_dhf_tail and compare
# MTHFR present or absent at matched NADPH: the hexaglutamate is then
# split between this reduction and the MTHFD1 oxidation in
# l10b_mthfd1_glu6, so the formyl donor reaching GART falls as the
# trapped methyl pool rises. Illustrative, since the rate is borrowed
# from the monoglutamate reaction.
start: dict[Stock, Quantity] = {methyl6: 0 * U}
