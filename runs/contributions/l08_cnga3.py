"""Q16281 RHEA:34963. Human cone channel 3A3:1B3 (PMID 34969976).
Use the heteromer cGMP fit in JBC S0021925820869166 Fig 1B,
17.8 µM, n=2 (illustrative patch, PDE9A convention 1 µM/U).
Q9NQW8. Include cAMP gating (664 µM in the same figure) and
CNGB3-dependent calcium-calmodulin inhibition. The patch data
support reduced subsaturating cGMP current with preserved maximum.
Count Na and Ca in both shared pools,
three A3 plus one B3 per delivered channel. Vary A3 with fixed B3
and cGMP to compare downstream Na/K pump demand.
"""

from cellmodel import Component, Quantity, Stock, U, flow, parameter, reads_amount
from runs.contributions.l08_cngb1 import RodCng
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l11_pkd1l3 import bath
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
    weak: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    # Rapid buffered CaM. Assume up to twofold cGMP midpoint shift
    # and 0.5 U calcium response scale. Lump occupied classes into
    # competing Hill weights, neglect mixed liganding and assume a
    # quarter efficacy for cAMP. No calibration of current fractions.
    weak_half = parameter(664 * U, within=(0.001, 1000))
    _effective = half * (1 + ca_in / (0.5 * U + ca_in))
    _g = RodCng.ligand / _effective
    _a = weak / weak_half
    _gate = (_g * _g + 0.25 * _a * _a) / (1 + _g * _g + _a * _a)
    calcium_entry = flow(source=ca_out, target=ca_in,
                         rate=RodCng.permeability * RodCng.channel * ca_out * _gate,
                         publish_total=True)
    entry = flow(source=RodCng.external, target=RodCng.internal,
                 rate=RodCng.permeability * RodCng.channel * RodCng.external * _gate,
                 publish_total=True)


a = cell.stock(cytosol, "available_cnga3", U)
b = cell.stock(cytosol, "available_cngb3", U)
surface = cell.stock(cytosol, "cone_cnga3_b3", U)
route = ConeCng(a=a, b=b, channel=surface, ligand=cgmp, weak=camp,
                ca_in=calcium, ca_out=bath, external=sodium_out, internal=sodium_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {a: 0 * U, b: 0 * U, surface: 0 * U}
