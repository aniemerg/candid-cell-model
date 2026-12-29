"""At equal VAPA message and free OSBP vary miR-106 occupancy.
Compare sterol and PI4P exchange and CERT delivery. Only accessible
messages recruit ribosomes. One completed chain and one OSBP form
one new contact in addition to the existing preassembled cohort.
Count contacts in both totals. No new lipid is created at docking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_vapa import message
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_osbp import contact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ContactAssembly(Component):
    source = (
        "Q9P0L0 CPX-489 1:1 VAPA-OSBP. PMID 24209621 FFAT-dependent "
        "tethering and lipid exchange. Assume rapid ER insertion after "
        "translation, stable contacts over the l12_osbp pulse and a "
        "1 T encounter at unit inputs faster than the 0.2/T lipid "
        "exchange scale. Message competition and shortening already "
        "represented in VAPA and CNOT routes."
    )
    anchored: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * anchored * mobile,
                 per_cycle=[move(1, anchored, assembled), spend(1, mobile)], publish_extent=True)


engaged = cell.stock(cytosol, "vapa_ribosomes", U)
vapa = cell.stock(cytosol, "available_er_vapa", U)
osbp = cell.stock(cytosol, "mobile_osbp", U)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=vapa).named("translate_vapa"),
    ContactAssembly(anchored=vapa, mobile=osbp, assembled=contact),
    Access(pool=vapa).named("er_vapa_access"),
    Access(pool=osbp).named("mobile_osbp_access"),
    synthesis(osbp, 0 * U / T, source="Optional unbound OSBP pulse."),
    degradation(osbp, 0.02 / T, source="Borrow SGMS1 50 T lifetime for free OSBP."),
    degradation(vapa, 0.02 / T, source=(
        "Borrow SGMS1 lifetime. PMID 29449567 Data 2 row 5303 hepatocyte "
        "VAPA 78.387 and 72.656 h do not specify free or anchored T."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (engaged, vapa, osbp)}
