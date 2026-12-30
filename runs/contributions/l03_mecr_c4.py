"""RH-41812. The first mtFAS round: C4 reduction and the C6 primer.

UniProtKB 2026_04 lists RHEA:41812 for MECR Q9BV79 isoform 1 in
mitochondria: (2E)-butenoyl-[ACP] + NADPH gives butanoyl-[ACP]
(PMID 18479707). This cell starts matrix fatty acid synthesis at a
given hexanoyl-ACP primer in l03_oxsm, so the C4 round, and with it
the origin of that primer, was missing: the primer pool was a start
value with no source.

Here MECR reduces butenoyl-ACP to butanoyl-ACP, OXSM condenses that
primer with malonyl-ACP from l03_mcat to 3-oxohexanoyl-ACP, the
HSD17B8:CBR4 complex of l02_cbr4 reduces it, and HTD2 with MECR
finishes the round, so hexanoyl-ACP now has a producer as well as a
consumer. Every enzyme, the free carrier and both nicotinamide and
malonyl pools are the existing ones.

Another component sees the two rounds compete. Each C4 round takes one
malonyl-ACP, two NADPH and one free carrier that the C6 round of
l03_oxsm, l02_cbr4 and l06_mecr also need, and it returns one free
carrier to MCAT. MECR itself is shared between the C4, C6 and C8
reductions, so a new primer and the existing elongation draw on one
enzyme. More primer means more octanoyl-ACP for lipoyl synthesis
through l03_lipt2 and the ACP pool of l10_acp.

Butenoyl-ACP has no producer here, since the acetyl primer and the
first condensation are not modeled, so it starts empty with an
optional supply and the default cell is unchanged. Rates are borrowed
from the C8 round of l06_mecr, l03_oxsm and l02_cbr4 with no chain
preference assumed, which the C6 preference reported for human OXSM
(PMID 17242430, as l03_oxsm records) argues against for the
condensation step: read the C4 condensation as an upper bound.
Carriers are conserved: each round consumes one loaded and one
malonyl carrier and returns one free one. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l02_cbr4 import KetoacylReduction, active as kar
from runs.contributions.l03_mcat import free, malonyl
from runs.contributions.l03_oxsm import ACPCondensation, active as oxsm, hexanoyl
from runs.contributions.l03_p5cs import nadp, nadph
from runs.contributions.l06_mecr import EnoylReduction, htd2, mecr
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ButenoylReduction(EnoylReduction):
    source = (
        "RHEA:41812 with PMID 18479707 for the human enzyme; no rate in "
        "these units. Borrow the C8 reduction coefficient of l06_mecr, "
        "one NADPH per double bond, protons buffered. The dehydration "
        "port is unused for this entry, so its rate is set to zero and "
        "the C4 enoyl ester enters as the intermediate."
    )


class C4Condensation(ACPCondensation):
    source = (
        "Borrow the C6 condensation coefficient of l03_oxsm for the "
        "butanoyl primer. PMID 17242430 reports a C6 preference for "
        "human OXSM, so equal rates overstate this round."
    )


class C6Processing(KetoacylReduction):
    source = "Borrow the C8 keto reduction of l02_cbr4 for the C6 ester."


class C6Finish(EnoylReduction):
    source = "Borrow the C8 dehydration and reduction of l06_mecr for the C6 ester."


butenoyl, butanoyl, keto6, hydroxy6, enoyl6 = (
    cell.stock(matrix, name, U) for name in (
        "trans_2_butenoyl_acp", "butanoyl_acp", "three_oxohexanoyl_acp",
        "three_r_hydroxyhexanoyl_acp", "trans_2_hexenoyl_acp",
    )
)
parts: tuple[Component, ...] = (
    ButenoylReduction(dehydratase=htd2, reductase=mecr, substrate=butenoyl,
                      intermediate=butenoyl, product=butanoyl, donor=nadph,
                      spent=nadp, dehydration=0 / (U * T)).named("l03b_mecr_c4_reduction"),
    C4Condensation(enzyme=oxsm, primer=butanoyl, extender=malonyl, released=free,
                   product=keto6, gas=co2).named("l03b_oxsm_c4_condensation"),
    C6Processing(holo=kar, substrate=keto6, product=hydroxy6, donor=nadph,
                 spent=nadp).named("l03b_cbr4_c6_reduction"),
    C6Finish(dehydratase=htd2, reductase=mecr, substrate=hydroxy6, intermediate=enoyl6,
             product=hexanoyl, donor=nadph, spent=nadp).named("l03b_mecr_c6_finish"),
    Access(pool=butanoyl).named("l03b_butanoyl_acp_access"),
    Access(pool=keto6).named("l03b_oxohexanoyl_acp_access"),
    Access(pool=hydroxy6).named("l03b_hydroxyhexanoyl_acp_access"),
    Access(pool=enoyl6).named("l03b_hexenoyl_acp_access"),
    synthesis(butenoyl, 0 * U / T, source="Optional C4 enoyl carrier input. The acetyl primer and the first condensation are not modeled."),
    degradation(butenoyl, 0.05 / T, source="Borrow the 20 T scale of the other matrix fatty acid intermediates."),
)
# Malonyl-ACP, the free carrier, NADPH, the enzymes and hexanoyl-ACP
# keep their owners' policies in l03_mcat, l03_p5cs, l03_oxsm, l02_cbr4
# and l06_mecr. Illustrative: supply butenoyl-ACP and compare
# octanoyl-ACP and lipoyl supply with and without the C4 round.
start: dict[Stock, Quantity] = {
    butenoyl: 0 * U, butanoyl: 0 * U, keto6: 0 * U, hydroxy6: 0 * U, enoyl6: 0 * U,
}

parts = (*parts, *shared_draws(butenoyl))
