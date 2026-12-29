"""A second ATP-dependent mark competes with immediate CRY1 recognition.

R-HSA-9859676 and PMID 19833968. Interpret the l09_fbxl3 mark as
S71 in this pulse. Direct evidence is stronger for S71 than S280.
Use the smaller S280 stability effect as motivation for a sensitivity
case. Neither site order nor additivity is established. Use optional
active alpha2-beta2-gamma1 (alpha2 catalytic) with rapid nuclear
access as for alpha1. Hepatocyte total copies in PMID 35579278 do
not set nuclear kinase activity. Keep the PER-free cohort separate.

At matched nuclear client, ligases and donor compare absent and
supplied active alpha2 trimer. Follow FBXL3 vs FBXL21 occupancy,
tagging and shared proteasome use. Both ligases return on tagging.
One additional ATP gives ADP per double client, with both phosphates
retained through disposal. Tagged and later pools aggregate states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_fbxl3 as f3, l09_fbxl21 as f21
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_gamma1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class CrySecondSite(AMPKInput):
    source = (
        "R-HSA-9859676. Borrow alpha2 kinase scale 0.4/(U² T) from "
        "l07_ampk_ck1e with tenfold gamma1 ceiling (PMID 26542978)."
    )


class DoubleRecognition(f3.CryRecognition):
    source = (
        "PMID 19833968. Assume 25% higher FBXL3 encounter than S71 alone. "
        "Equal FBXL21 kinetics, dissociation and donor use across forms."
    )


double = cell.stock(nucleus, "cry1_s71p_s280p", U)
bound3 = cell.stock(nucleus, "scf_fbxl3_cry1_2p", U)
bound21 = cell.stock(nucleus, "scf_fbxl21_cry1_2p", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (double, bound3, bound21)}
parts: tuple[Component, ...] = (
    CrySecondSite(trimer=active, kinase=f3.primed, marked=double,
                  atp=atp_c, adp=adp_c, signal=amp, boost=9).named("cry1_s280_second_site"),
    DoubleRecognition(ligase=f3.active, client=double, bound=bound3, package=f3.nuclear_donor,
                      tagged=f3.tagged, encounter=1.25 / (U * T)),
    f21.WeakTagging(ligase=f21.active, client=double, bound=bound21, package=f3.nuclear_donor,
                    tagged=f3.tagged).named("fbxl21_cry1_2p_tag"),
    *(Access(pool=s).named("cry1_double_access_" + s.key.replace(".", "_"))
      for s in (double, bound3, bound21)),
)
