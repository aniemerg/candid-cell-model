"""R-HSA-5693681, DUOX1 reduces O2 to hydrogen peroxide. This cell
iodinates thyroglobulin with that peroxide and couples the iodotyrosines
into thyroxine (l06_tpo, l05_tg_coupling), both drawing on a follicular
H2O2 pool that nothing produced: l06_tpo says it works at fixed luminal
peroxide and starts the stock at zero. DUOX1 with its maturation factor
DUOXA1 is the producer, so the whole thyroid arm can now be driven from
NADPH and oxygen.

What limits the step: the matured DUOX1:DUOXA1 pair at the apical
membrane, cytosolic NADPH, which this cell shares between the
thioredoxin and glutathione systems, the pterin rescue of
l06_bh4_ascorbate and every reductive biosynthesis, and dissolved
oxygen, shared with the oxidases and the respiratory chain. How the
product is used next: each peroxide is spent either on an
organification step, where TPO puts one iodide on a thyroglobulin
tyrosine, or on a coupling step that makes one thyroxine, so DUOX1
output sets how much of the iodide that NIS and pendrin bring in
becomes hormone, and it competes with those two reactions for nothing
else. Two electrons from NADPH per peroxide, with protons buffered.

Calcium activation of DUOX1 and the calcium-dependent gating of its
NADPH oxidase domain are left out, not set to zero, and so is the
superoxide intermediate: the reaction is written as the two-electron
reduction its product implies.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_csad import oxygen
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l06_tpo import peroxide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalOxidase(Component):
    source = (
        "R-HSA-5693681 with DUOXA1 in the catalyst and PMID 16651268, "
        "20826581 and 15972824 among its references, as recalled and "
        "not re-read here: DUOX1 needs DUOXA1 to leave the ER and "
        "reach the apical membrane, where it makes hydrogen peroxide "
        "for thyroid peroxidase. No turnover number is taken from "
        "them. Borrowed: the 1/(U U T) dilute two-substrate scale this "
        "cell uses for membrane oxidases, so one unit of enzyme at "
        "unit NADPH and oxygen makes one peroxide per T. Assumed: the "
        "matured pair is counted as one active unit, one NADPH and one "
        "oxygen per peroxide with no superoxide intermediate resolved, "
        "release into the follicular pool of l06_tpo, and no calcium "
        "gate, which is the main thing left out here."
    )
    enzyme: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    generate = cycle(rate=activity * enzyme * reduced * gas,
                     per_cycle=[move(1, reduced, oxidized), spend(1, gas), form(1, product)],
                     publish_extent=True)


# Owned here: the matured apical DUOX1:DUOXA1 pair. The follicular
# peroxide pool keeps its owner (l06_tpo) with the policy in
# l05_tg_coupling, NADPH and NADP keep l05_txnrd1 with the share in
# l05_spr, and oxygen keeps l02_csad.
active = cell.stock(cytosol, "apical_duox1_duoxa1", U)
parts: tuple[Component, ...] = (
    ApicalOxidase(enzyme=active, reduced=nadph, oxidized=nadp, gas=oxygen,
                  product=peroxide).named("l06_duox1_peroxide_generation"),
    Access(pool=active).named("l06_duox1_active_access"),
    synthesis(active, 0 * U / T, source=(
        "Optional thyroid apical cohort, as for TPO in l06_tpo. This "
        "cell makes none by default."
    )),
    degradation(active, 0.05 / T, source="Borrow the 20 T apical lifetime used for TPO."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
