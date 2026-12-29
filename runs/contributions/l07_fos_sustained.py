"""Read sustained nuclear ERK2 and RSK activity on newly arrived FOS.

OPM-P36507-P01100. MEK2 acts upstream of ERK2 in l05_mek2_ubtf.
Murphy et al. doi:10.1038/ncb822 motivates stabilization by sustained
ERK/RSK signaling. Assign S374 to ERK2 and S362 to RSK. Treat nuclear
RSK as independently supplied. Permit either order and leave later
DEF-dependent marks unresolved. Isolate this branch from S32P and
SUMO editing during a short comparison. Hold JUN and CCND1 capture
and output rates equal across phosphoforms.

At matched total FOS arrival and RSK, compare early versus persistent
ERK2 for CCND1 RNA. Each modification costs one ATP. Include single
and dual marks on free, dimer and occupied forms until protein loss.
Borrow S374 protection for the dual state without further gain.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_fos_sumo as f
from runs.contributions.l05_mek2_ubtf import marked as erk, atp_c, adp_c
from runs.contributions.l05_mettl1_s27 import rsk
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l07_fos_s374 import free as s374, FosS374
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class FosPriming(MitfKinase):
    source = "Borrow MITF and METTL1 1/(U² T) for each transfer under rapid ATP exchange."


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = ()
forms = {"s374p": s374}
for label in ("s362p", "s362p_s374p"):
    free, pair, occupied = (
        cell.stock(nucleus, f"{key}_{label}", U)
        for key in ("nuclear_fos", "fos_jun", "ccnd1_h3ac_ctnnb1_fos_jun")
    )
    forms[label] = free
    start.update({s: 0 * U for s in (free, pair, occupied)})
    parts += (
        degradation(free, (0.0625 if label == "s362p_s374p" else 0.25) / T,
                    source="Assume dual marking preserves the 16 T S374 lifetime."),
        f.NucleosomeContact(reader=f.jun, free=free, bound=pair).named(f"fos_jun_{label}"),
        f.NucleosomeContact(reader=pair, free=f.template, bound=occupied).named(f"ccnd1_ap1_{label}"),
        f.FosCompletion(productive=ac.productive, actb=f.tx.actb_available,
                        aldh2=f.tx.aldh2_available, available=occupied,
                        message=f.cc.incoming).named(f"ccnd1_fos_{label}"),
        f.RemodelerAccess(pool=free).named(f"free_fos_{label}_access"),
        f.RemodelerAccess(pool=pair).named(f"fos_jun_{label}_access"),
    )
parts += (
    FosPriming(enzyme=rsk, before=f.free, after=forms["s362p"], atp=atp_c,
               adp=adp_c).named("fos_s362_first"),
    FosPriming(enzyme=rsk, before=s374, after=forms["s362p_s374p"], atp=atp_c,
               adp=adp_c).named("fos_s362_second"),
    FosS374(kinase=erk, before=forms["s362p"], after=forms["s362p_s374p"],
            atp=atp_c, adp=adp_c).named("fos_s374_second"),
)
