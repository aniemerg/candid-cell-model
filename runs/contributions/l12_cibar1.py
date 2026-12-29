"""PMID 27528616: Chibby-dependent centriolar FAM92A localization,
membrane remodeling and primary ciliogenesis. In a primary cilium
pulse with CIBAR2 absent, vary available FAM92A at fixed Chibby.
Follow basal Rabin8 delivery and count one Chibby and one FAM92A
binding unit per pair or tether plus one loaded carrier and appendage
per tether. Keep the mitochondrial CIBAR1 fraction outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cep164 import loaded, rab, basal, assembled, docked
from runs.contributions.l12_cibar2 import ChibbyBinding, ChibbyDocking, cby
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Fam92aDocking(ChibbyDocking):
    source = (
        "Transfer the airway Chibby recruitment model (PMC4195830) to "
        "the FAM92A pair as a conditional docking hypothesis. Borrow "
        "CIBAR2 encounter 1/(U² T), escape 0.5/T and docking 1/T. "
        "No direct binding to Rabin8 inferred."
    )


bar, pair, contact = (
    cell.stock(cytosol, name, U) for name in (
        "cibar1_binding_units", "cby1_cibar1", "cby1_cibar1_rabin8_cep164_contact",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=cby).named("ciliary_chibby_access"),
    ChibbyBinding(scaffold=cby, partner=bar, assembled=pair).named("cibar1_recruitment"),
    Fam92aDocking(complex_=pair, carrier=loaded, site=assembled, tether=contact,
                  attached=docked, targeting=rab, delivered=basal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bar, pair, contact)}
