"""O94886 RHEA:29671. PMID 37543036 monomeric high-threshold channel.
PMC11193453 Fig 2, HEK-derived patch currents at -80 mV, -100 mmHg:
activation and deactivation time constants 196 and 147 ms. Borrow
their ratio for a duty-averaged gate, assuming comparable time in
high and relaxed tension. Surface availability conditional. Ignore
replacement during this brief gating window. Hepatocyte hours for
total protein do not set surface residence or map directly to T.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceStretch(Component):
    source = (
        "Assume high-tension openings average 1/T and persist until "
        "relaxation without adaptation. Track only Ca under an inward "
        "gradient with other currents buffered, no obligatory exchange. "
        "Assume one tenth PIEZO2 effective entry per open U for a "
        "small-conductance channel, not a measured permeability ratio."
    )
    shut: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    drive = parameter(1 / T, nonnegative=True)
    relax = parameter((196 / 147) / T, nonnegative=True)
    entry = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=shut, target=opened, rate=drive * shut)
    close = flow(source=opened, target=shut, rate=relax * opened)
    influx = flow(source=external, target=internal, rate=entry * opened * external,
                  publish_total=True)


shut = cell.stock(cytosol, "surface_tmem63a_closed", U)
opened = cell.stock(cytosol, "surface_tmem63a_open", U)
parts: tuple[Component, ...] = (
    SurfaceStretch(shut=shut, opened=opened, external=bath, internal=calcium),
)
start: dict[Stock, Quantity] = {shut: 0 * U, opened: 0 * U}
