"""R-HSA-5686286: PALM-C100-CKAP4 carries SFTPA from outside into the
lamellar body (Reactome human release 99, parent R-HSA-5683826
Surfactant metabolism, BlackBoxEvent, referenced PMID 20054143).

Cargo arm only. The carrier already exists: l12_ckap4.surface_ckap4 is
the surface receptor pool and l01_ckap4_acyl loads it by C100
palmitoylation, which is the PALM-C100 form this event names. That pool
is read here as a retained catalyst and never spent, so the DKK1 arm in
l12_ckap4 stays the single spender of it and needs no policy. CKAP4
synthesis and loss keep their existing owners; the hepatocyte copy number
(2.15e+06 copies/cell, Niu PMID 35579278 EV2 Tab3 row 5227) and
half-life (124.3 and 116.5 h, Mathieson PMID 29449567 Data 2 row 887)
are recorded there, not duplicated here.

Reactome lists CKAP4, SFTA3 (P0C7M3) and SFTPA2 (Q8IWL1) as both input
and output of the BlackBoxEvent, which is how Reactome writes a carrier
that is not consumed; it does not mean the cargo stays outside. The
measured direction of the step is net internalization of SFTPA by
CKAP4/P63-bearing alveolar type II cells, so the cargo is moved and the
carrier retained. SFTA3 and SFTPA2 are pooled into one cargo stock: the
event gives no stoichiometry between them, and nothing downstream yet
distinguishes them.

Context: this is alveolar type II physiology. In this generic cell the
receptor pool starts empty and is only filled when the CKAP4 arm is
driven, so the delivery rate is zero unless that state is supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ckap4 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CarrierUptake(Component):
    source = (
        "Assumed, not measured: uptake = clearance * carrier * cargo / "
        "(1 U + cargo), a saturating per-carrier clearance with a unit "
        "cargo midpoint. clearance = 1 / (U * T) is an order-of-magnitude "
        "placeholder. It absorbs binding affinity, the endocytic step and "
        "the fusion of the carrier vesicle with the lamellar body as one "
        "rate, because the event is a BlackBoxEvent with no resolved "
        "intermediates and no human rate constant was located for SFTPA "
        "internalization. The constant 1 U in the denominator keeps the "
        "rate finite when the cargo pool empties. The carrier is read, "
        "not spent, so one receptor turns over many cargo molecules; "
        "recycling of the carrier is therefore implicit rather than "
        "modelled as a separate return step."
    )
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    clearance = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=cargo, target=lumen,
                   rate=clearance * carrier * cargo / (1 * U + cargo),
                   publish_total=True)


extracellular, delivered = states = tuple(cell.stock(cytosol, label, U) for label in (
    "l02b_extracellular_sftpa", "l02b_lamellar_body_sftpa",
))
parts: tuple[Component, ...] = (
    CarrierUptake(carrier=free, cargo=extracellular, lumen=delivered).named("l02b_sftpa_carrier_uptake"),
    Access(pool=extracellular).named("l02b_extracellular_sftpa_access"),
    Access(pool=delivered).named("l02b_lamellar_sftpa_access"),
)
# Starting amounts: unknown secreted SFTPA outside this cell is left at
# zero rather than guessed, so an illustrative run supplies it.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
