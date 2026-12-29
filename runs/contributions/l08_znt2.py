"""Optional mammary secretory vesicle state alongside lysosomal ZnT2.

Q9BRI3 rows 648327 and 648336. PMID 25016022 supports transient ZnT2
redistribution and loss after prolactin stimulation in mammary epithelial
cells. PMC5766956 links ZnT2 to vesicular V-ATPase function. Assume a
shared sorting-competent cohort and a permissive receptor-bound signal.
Keep distinct lumen loads. Competition with lysosomal proton-driven cargo
is indirect via AP-3 sorting, zinc and ATP, never a shared lumen.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l08_zinc as z, l11_ap3, l12_prl
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecretoryZinc(Component):
    source = (
        "PMID 25016022. Use surface PRL with two receptors as a signal proxy. "
        "Pool ubiquitination and transit into the AP-3 capture timescale. "
        "Assume half-maximal pump recruitment at 0.25 U vesicular ZnT2. "
        "Borrow the ideal 10 H+/3 ATP recovery law from l08_zinc for a "
        "separate local pump population. Phosphate and water buffered."
    )
    stimulus: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    sorted: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    routing = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    deliver = flow(source=precursor, target=sorted,
                   rate=routing * stimulus * precursor, publish_total=True)
    recover = cycle(
        rate=activity * pump * reserve * atp * sorted / (sorted + 0.25 * U),
        per_cycle=[move(10, reserve, acid), move(3, atp, adp)],
        publish_extent=True,
    )


vesicle = cell.subject("mammary_secretory_vesicle", "compartment")
carrier = cell.stock(vesicle, "active_znt2", U)
pump = cell.stock(vesicle, "active_v_atpase", U)
acid = cell.stock(vesicle, "available_protons", U)
reserve = cell.stock(cytosol, "mammary_vesicle_displaced_protons", U)
stored = cell.stock(vesicle, "zinc", U)
route = SecretoryZinc(stimulus=l12_prl.ready, precursor=l11_ap3.precursor,
                      sorted=carrier, pump=pump, reserve=reserve, acid=acid, atp=atp_c, adp=adp_c)
transport = z.ZincAntiport(carrier=carrier, mobile=z.mobile, stored=stored,
                           acid=acid, displaced=reserve).named("secretory_znt2")
parts: tuple[Component, ...] = (
    route, transport,
    degradation(carrier, 0.25 / T, source="Assume one 4 T mean lifetime after routing."),
    synthesis(pump, 0 * U / T, source="No continuing insertion during this optional pulse."),
    degradation(pump, 0.1 / T, source="Borrow l08_zinc pump lifetime."),
)
# Seed e.g. 1 U each of PRL offered, AP-3 sites, precursor, acid and pump.
# Include carrier and its loss in the existing precursor cohort balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, pump, acid, reserve, stored)}
