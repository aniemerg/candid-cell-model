"""Q16281 RHEA:34963. Human cone channel 3A3:1B3 (PMID 34969976).
Use the heteromer cGMP fit in JBC S0021925820869166 Fig 1B,
17.8 µM, n=2 (illustrative patch, PDE9A convention 1 µM/U).
Omit weaker cAMP gating (664 µM in same figure), CaM modulation,
Ca current and voltage dynamics. Count Na in both shared pools,
three A3 plus one B3 per delivered channel. Vary A3 with fixed B3
and cGMP to compare downstream Na/K pump demand.
"""

from cellmodel import Component, Quantity, Stock, U, flow, parameter
from runs.contributions.l08_cngb1 import RodCng
from runs.contributions.l10_cyclase import cgmp
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConeCng(RodCng):
    source = (
        "Optional stable chain pulse, same lumped surface delivery and "
        "nominal saturated inward permeability as RodCng for comparison. "
        "Assume negligible ligand depletion and inward driving force."
    )
    half = parameter(17.8 * U, within=(0.001, 1000))
    _gate = RodCng.ligand * RodCng.ligand / (half * half + RodCng.ligand * RodCng.ligand)
    entry = flow(source=RodCng.external, target=RodCng.internal,
                 rate=RodCng.permeability * RodCng.channel * RodCng.external * _gate,
                 publish_total=True)


a = cell.stock(cytosol, "available_cnga3", U)
b = cell.stock(cytosol, "available_cngb3", U)
surface = cell.stock(cytosol, "cone_cnga3_b3", U)
route = ConeCng(a=a, b=b, channel=surface, ligand=cgmp, external=sodium_out, internal=sodium_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {a: 0 * U, b: 0 * U, surface: 0 * U}
