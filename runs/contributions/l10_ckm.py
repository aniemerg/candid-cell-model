"""Supply an optional MM-CK cohort in the SERCA1 pulse. At matched
phosphocreatine and ADP, compare pump access to ATP across active
CKM amounts. Count ATP+ADP and creatine+phosphocreatine during either
transfer. The common denominator preserves the CKB equilibrium ratio
for requested fluxes before competition. No local channeling inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_creatine import creatine, phosphocreatine
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleCreatineBuffer(Component):
    source = (
        "P06732 RHEA:17157. PMID 2318892 links chicken muscle MM-CK "
        "to SR calcium uptake. Transfer that context to a well-mixed "
        "human muscle scenario. Borrow Kobs 166 from PMID 36398 "
        "(pH 7, 38 C, free Mg 1 mM). Assume two independent saturable "
        "binding sites per catalytic unit for adenylates and creatines "
        "with common 1 U scale. Maximum recovery 1/T matches CKB's "
        "dilute coefficient, without extrapolating unbounded turnover."
    )
    sites: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    ratio = parameter(166, within=(0.001, 10000))
    _capacity = maximum * sites / ((1 * U + atp + adp) * (1 * U + free + charged))
    store = cycle(rate=_capacity * free * atp / ratio,
                  per_cycle=[move(1, free, charged), move(1, atp, adp)], publish_extent=True)
    recover = cycle(rate=_capacity * charged * adp,
                    per_cycle=[move(1, charged, free), move(1, adp, atp)], publish_extent=True)


active = cell.stock(cytosol, "active_mm_ck_sites", U)
route = MuscleCreatineBuffer(sites=active, free=creatine, charged=phosphocreatine,
                             atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional muscle cohort of preassembled homodimer sites."),
    degradation(active, 0.05 / T, source="Assume 20 T persistence beyond calcium pulse."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
