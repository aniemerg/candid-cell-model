"""Human SDSL, Q96GA7, GO:0003941. NCBI Gene 113675 summarizes lower
activity than liver SDS in biochemical comparisons. No SDS kinetics
transferred. Assume PLP-loaded cytosolic enzyme, negligible threonine
competition and rapid conversion of the intermediate to pyruvate.

With a finite ASCT1 serine pulse, each diverted C3 unit bypasses SHMT1
and becomes available to pyruvate transport. One nitrogen enters the
cytosolic ammonium pool per pyruvate. Protonation is implicit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_asct1 import serine
from runs.contributions.l10_pyruvate import pyruvate
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineElimination(Component):
    source = (
        "Assume low substrate relative to Km. At 1 U enzyme choose 0.1/T, "
        "one tenth of the SHMT1 unit-input forward scale for a minor branch. "
        "The relative flux is illustrative, not an assay ratio."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    efficiency = parameter(0.1 / (U * T), nonnegative=True)
    eliminate = cycle(
        rate=efficiency * active * substrate,
        per_cycle=[move(1, substrate, carbon), form(1, nitrogen)],
        publish_extent=True,
    )


sdsl = cell.stock(cytosol, "sdsl_plp", U)
reaction = SerineElimination(active=sdsl, substrate=serine, carbon=pyruvate, nitrogen=ammonium)
supply = synthesis(sdsl, 0.02 * U / T, source="Assume steady replacement at 1 U holoenzyme.")
loss = degradation(sdsl, 0.02 / T, source="Assume 50 T lifetime, slow relative to serine exchange.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {sdsl: 1 * U}


# SDSL (UniProt Q96GA7, RHEA:19169) supplies the cytosol pool read by SerineElimination.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SDSL", sdsl, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
