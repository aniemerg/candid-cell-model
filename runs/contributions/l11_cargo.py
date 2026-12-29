"""Follow a synthetic cohort of surface proteins through MYO6-linked uptake.

The two states share the cytosol inventory for bookkeeping. Begin with one
unit entirely at the surface, without inferring background protein amounts.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_myosin import (
    internal_cargo as internalized, surface_cargo as surface, traffic as transport,
)

# Uptake and inward movement now share a single rate law in VesicleTraffic.
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {surface: 1 * U, internalized: 0 * U}
