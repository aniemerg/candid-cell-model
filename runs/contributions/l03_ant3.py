"""P12236 RHEA:34999. Select the inner membrane ANT3 cohort
and net ATP export under polarization. The existing ANT1 and ANT2
routes remain separate. New precursor competes with ANT1 and
SLC25A40 for carrier insertion before exchanging nucleotides.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l03_ant1 as ref
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ANT3Exchange(ref.ANT1Exchange):
    source = (
        "P12236. Borrow ANT1 1.6/T maximum with 1 U half responses "
        "for matrix ATP, cytosolic ADP and drive. Charge one drive "
        "equivalent per exported ATP with one returning ADP. "
        "Ignore reverse transport over this energized interval."
    )


precursor, held, engaged, active = (
    cell.stock(matrix, name, U) for name in (
        "ims_slc25a6_precursor", "tim_bound_slc25a6", "timm22_slc25a6", "inserted_ant3",
    )
)
delivery = ref.TIMCarrierDelivery(free=ref.slots, client=precursor, held=held, gate=ref.timm22,
                                  engaged=engaged, inserted=active).named("ant3_import")
route = ANT3Exchange(carrier=active, drive=ref.gradient, inside_atp=ref.atp_m,
                     outside_adp=ref.adp_c, inside_adp=ref.adp_m, outside_atp=ref.atp_c)
# PMID 29449567 Data 2 row 4413 nondividing hepatocytes. Use mean
# of 110.814 and 103.072 h with l03_acsf2 local 10 min/T mapping.
loss = 0.693147 / (106.943 * 6 * T)
parts: tuple[Component, ...] = (
    delivery, route,
    synthesis(precursor, loss * (0.5 * U), source="Assume import supporting half a U inserted ANT3."),
    degradation(active, loss, source="Hepatocyte ANT3 turnover proxy above."),
)
# Compare cytosolic pump ATP at fixed respiratory drive input. Exchange
# conserves ATP plus ADP separately on either side of the membrane.
start: dict[Stock, Quantity] = {x: 0 * U for x in (precursor, held, engaged, active)}
