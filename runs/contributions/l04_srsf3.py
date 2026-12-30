"""Garg et al., doi:10.1016/j.molcel.2024.09.008, Figs 5–6.
Reconstituted human Microprocessor shows reduced inverse processing
with SRSF3. Interpret the pooled let-7 signal as susceptible pri-let-7c
in this comparison. Transfer direction only, not absolute kinetics.
Leave productive cropping in l04_lin28b. Count one nonproductive RNA
set per inverse cleavage instead of precursor and productive flanks.

At fixed primary pulse and processor compare Dicer substrate delivery
with and without nuclear SRSF3. Include retained and inverted material
in primary balance. Factor occupancy is fast at trace primary abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l04_lin28b import processor, dicer
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class InverseProcessing(Component):
    source = (
        "Assume half the productive rate without cofactor and 0.5 U "
        "half-protection. Only unprotected encounters can cleave inversely."
    )
    active: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    primary: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    half = 0.5 * U
    invert = flow(source=primary, target=fragments,
                  rate=activity * active * primary * half / (half + factor))


srsf3 = cell.stock(nucleus, "available_srsf3", U)
fragments = cell.stock(nucleus, "inverse_let7_products", U)
parts: tuple[Component, ...] = (
    InverseProcessing(active=processor, factor=srsf3, primary=dicer.primary, fragments=fragments),
    synthesis(srsf3, 0.1 * U / T, source="Assume steady free supply at one U."),
    degradation(srsf3, 0.1 / T, source="Borrow Microprocessor 10 T renewal time."),
)
start: dict[Stock, Quantity] = {srsf3: 1 * U, fragments: 0 * U}


# SRSF3 (UniProt P84103, GO:0006406) supplies the nucleus pool read by InverseProcessing.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_srsf3 = measured_lifetime("SRSF3", srsf3)
parts = life_srsf3.renew(parts)
start.update(life_srsf3.start)
expression_birth = expression_sources.replace_supply(
    parts, "SRSF3", life_srsf3.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
