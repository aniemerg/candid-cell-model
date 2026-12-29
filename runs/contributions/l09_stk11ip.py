"""Q8N1F8. doi:10.1038/s41467-022-29461-8, mammalian lysosomal
phosphoproteomics, S404-dependent V-ATPase association and acidification.
Choose lysosomal STK11IP on the cytosolic face. A phospho-dependent
contact removes one reserve pump from acid recovery. Approximate weak
unmarked binding by zero and full inhibition while occupied. Compare
lysosomal histidine recovery through PHT1 at fixed displaced protons.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_zinc import reserve
from runs.contributions.l09_mtor_ulk import RaptorDocking, NutrientInhibition, active, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PumpContact(InhibitorBinding):
    source = (
        "Assume one pS404 per inhibited pump, 1/(U T) capture "
        "and 0.5/T release as for lysosomal LYCHOS binding. Bound "
        "pump protected until release, then mark accessible to reset."
    )


free, docked, marked, held, reset = (
    cell.stock(cytosol, name, U) for name in (
        "lysosome_surface_stk11ip", "mtorc1_stk11ip", "p404_stk11ip",
        "p404_stk11ip_v_atpase", "stk11ip_s404_phosphatase_activity",
    )
)
# Borrow ULK1 recruitment 2/(U T), release 0.5/T, transfer 1/(U T)
# and reset 0.5/(U T). No assumption of shared phosphatase identity.
parts: tuple[Component, ...] = (
    RaptorDocking(surface=active, substrate=free, pair=docked).named("dock_stk11ip"),
    NutrientInhibition(phosphatase=reset, pair=docked, kinase=active, inhibited=marked,
                       substrate=free, atp=atp_c, adp=adp_c, pi=phosphate_c).named("mark_stk11ip"),
    PumpContact(inhibitor=marked, partner=reserve, bound=held).named("brake_lysosome_pump"),
    *(Access(pool=s).named("stk11ip_" + key + "_access") for s, key in (
        (free, "free"), (docked, "docked"), (marked, "marked"), (reserve, "pump"),
    )),
    synthesis(free, 0 * U / T, source="Optional localized STK11IP pulse."),
    degradation(free, 0.1 / T, source="Borrow lysosomal reserve 10 T free lifetime."),
    synthesis(reset, 0.1 * U / T, source="Assume one unit of effective S404 reset activity at balance."),
    degradation(reset, 0.1 / T, source="Assume 10 T lifetime as for the pump."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U, marked: 0 * U, held: 0 * U, reset: 1 * U}
