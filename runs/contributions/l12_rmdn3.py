"""Q96TC7. PMID 22131369 supports VAPB:PTPIP51 contact and
PMID 33938112 supports phosphatidic acid transfer in vitro.
PMID 23931759 supports mitochondrial PRELI:TRIAP1 delivery.
Model net forward transfer in an ER-rich pulse with rapid leaflet
exchange as in l03_tafazzin. No direct handoff inferred. Compare
STARD3 sterol transport and TAMM41 donor formation at limiting
VAPB. Count one PA backbone through ER, outer and inner stocks.
Contact holds one VAPB and RMDN3. Exchange retains both catalysts.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_vapb import VapContact, site
from runs.contributions.l03_crls1 import pa as inner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ctdnep1 import pa as er
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MitoContact(VapContact):
    source = "Borrow endosomal 1/(U T) encounter and 2 T dwell for one effective outer membrane contact."


class PhosphatidateRelay(Component):
    source = (
        "Assume two serial 1 T delays at unit carrier, dilute "
        "substrates and sustained inner consumption. Index outer "
        "membrane on cytosolic face and IMS carrier with inner "
        "membrane. No species selectivity or calcium flux inferred."
    )
    contact: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    delivery = parameter(1 / (U * T), nonnegative=True)
    transport = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=er, target=outer, rate=delivery * contact * er, publish_total=True)
    cross = flow(source=outer, target=inner, rate=transport * carrier * outer, publish_total=True)


free = cell.stock(cytosol, "outer_membrane_rmdn3", U)
contact = cell.stock(cytosol, "vapb_rmdn3", U)
outer = cell.stock(cytosol, "outer_mitochondrial_phosphatidate", U)
carrier = cell.stock(matrix, "ims_prelid1_triap1", U)
parts: tuple[Component, ...] = (
    MitoContact(site=site, partner=free, contact=contact),
    PhosphatidateRelay(contact=contact, carrier=carrier, er=er, outer=outer, inner=inner),
    Access(pool=free).named("rmdn3_access"),
    synthesis(free, 0 * U / T, source="Optional mitochondrial RMDN3 supply."),
    degradation(free, 0.05 / T, source="Borrow VAPB background 20 T scale, no conversion of liver hours."),
    synthesis(carrier, 0 * U / T, source="Optional assembled PRELID1:TRIAP1 supply."),
    degradation(carrier, 0.05 / T, source="Assume mean 20 T carrier lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, contact, outer, carrier)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rmdn3 = measured_lifetime("RMDN3", free)
parts = life_rmdn3.renew(parts)
start.update(life_rmdn3.start)
