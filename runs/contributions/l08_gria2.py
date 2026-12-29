"""P42262. Treat the KIF5C-delivered GluA2-containing tetramers
as edited neuronal receptors. PMID 1317970 supports low calcium
permeability with GluR-B. Follow the sodium component of AMPA
permeation (PMID 33602810), omitting calcium and potassium. A
generic reversible calcium annotation cannot set this cohort's flux.

Compare sodium pump turnover at equal glutamate and dendritic
surface receptor input with or without DNM3 recycling. Receptors
that diffuse into the bulk surface are outside this local stimulus.
Each entry removes one Na from the bath and adds one to cytosol.
The existing delivery and recycling reactions own receptor amounts.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_eaat2 import outside
from runs.contributions.l12_kif5c import local


class LocalGlua2(Component):
    source = (
        "Assume rapid gating with an effective 1 U glutamate midpoint "
        "as for GluN1 ligand occupancy and negligible ligand depletion. "
        "Borrow the GluA4 0.1/(U T) sodium coefficient at saturation "
        "under fixed inward drive. Average over desensitization."
    )
    receptors: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    drive = parameter(0.1 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    entry = flow(source=bath, target=cyt,
                 rate=drive * receptors * bath * ligand / (midpoint + ligand),
                 publish_total=True)


route = LocalGlua2(receptors=local, ligand=outside, bath=sodium_out, cyt=sodium_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}
