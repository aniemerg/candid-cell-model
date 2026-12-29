"""Human-GEM MAR04001. Select straight-chain ACOX1 Q15067
and keep its FAD bound. Supply cis-6 C12 by the alternative
C14 linoleate route analogous to l03_ech1. NCBI Gene 1891
supports dual targeting and 3E,5Z to 2E,4E from rat ECH1.
PMID 1495956 motivates the preceding exchange in mitochondrial
extracts. Assume peroxisomal ECI2 accepts this reverse direction
and both enzymes tolerate distal 8Z. Optional tracer branch.

Compare CROT and PECR input at fixed linoleate with auxiliary
exchange on or off. Relative to direct C14 hydration this costs
one more NADPH and one more flavin reduction at convergence on
2E,6Z C12. Both release one acetyl-CoA and one NADH. Only the
common flavin reset consumes O2 and releases peroxide.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_px_gla as g
from runs.contributions.l03_n6_auxiliary import TrieneShift
from runs.contributions.l06_px_n6 import i14, two
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AuxiliaryEntry(TrieneShift):
    source = (
        "Borrow symmetric 0.5/(U T) matrix exchange conditionally. "
        "No measured human ECI2 diversion rate. Switched off by default."
    )


class PeroxisomalEch1(TrieneShift):
    source = "Q13011. Borrow l03_ech1 dilute rates for a separate peroxisomal cohort."


px = g.px
red = g.red
ref = g.ref
ech1 = cell.stock(px.peroxisome, "active_ech1", U)
shifted, conjugated, three, enoyl, hydroxy, keto, cis = states = tuple(
    cell.stock(px.peroxisome, name, U) for name in (
        "trans_3_cis_5_8_c14_coa", "trans_2_4_cis_8_c14_coa", "trans_3_cis_8_c14_coa",
        "trans_2_cis_8_c14_coa", "hydroxy_3r_cis_8_c14_coa", "oxo_3_cis_8_c14_coa",
        "cis_6_dodecenoyl_coa",
    )
)
entry = AuxiliaryEntry(enzyme=red.isomerase, direct=i14[0], shifted=shifted, k=0 / (U * T))
# Mathieson PMID 29449567 Data 2 row 1362. As in l03_ech1, use
# mean total human hepatocyte half-life as proxy at 10 min/T.
loss = 0.693147 / (249.924 * 6 * T)
parts: tuple[Component, ...] = (
    entry,
    PeroxisomalEch1(enzyme=ech1, direct=shifted, shifted=conjugated),
    red.DieneReduction(enzyme=red.decr2, diene=conjugated, donor=red.nadph, spent=red.nadp,
                       intermediate=three).named("px_c14_cis8_reduce"),
    g.TransThreeShift(cis=three, enzyme=red.isomerase, common=enoyl).named("px_c14_cis8_shift"),
    ref.StraightChainHydration(full=ref.dbp.active, hydratase=ref.hyd, dehydrogenase=ref.dh,
                               enoyl=enoyl, hydroxy=hydroxy, keto=keto, nad=ref.dbp.nad,
                               nadh=ref.dbp.nadh).named("px_c14_cis8_middle"),
    g.MonoeneSplit(enzyme=px.acaa1, keto=keto, free=px.coa, c2=px.acetyl, shorter=cis).named("px_c14_cis8_split"),
    g.PolyeneOxidation(ready=px.acox1, reduced=g.full_red, ester=cis, trans=two).named("px_c12_cis6_full"),
    g.PolyeneOxidation(ready=px.processed, reduced=g.cut_red, ester=cis, trans=two).named("px_c12_cis6_cut"),
    *(Access(pool=s).named("px_cis6_" + name) for s, name in (
        (i14[0], "entry"), (shifted, "shift"), (conjugated, "reduce"), (cis, "oxidation"),
    )),
    synthesis(ech1, 0 * U / T, source="Optional peroxisomal ECH1 arrival only."),
    degradation(ech1, loss, source="Whole hepatocyte lifetime proxy."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, ech1)}
