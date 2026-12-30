"""Reversible SUMO1 pause in the RARB2 occupancy cycle.

With RAR/RXR supplied compare p300 engagement and RARB2 RNA across
SENP6 amounts. Paused sites retain receptor, promoter and one SUMO1.
UBC9 returns free upon transfer. Editing releases free SUMO1 without
recharging it. The other consumers share the same initial donor pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l04_rxra import bound
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RxraPause(Component):
    source = (
        "Reactome R-HSA-4341048. PMID 26116533 supports UBC9-dependent "
        "RXRalpha Lys108 modification preferentially without ligand. "
        "PMID 16912044 reports reduced RARalpha/RXRalpha transcription "
        "and reversal by SUSP1 (SENP6). Assume SUMO1 transfer only to "
        "the pre-p300 state, with half accessible as a proxy for ligand "
        "availability. Model repression as a pause until editing, an "
        "upper limit on interference with recruitment. Borrow l09_arf "
        "transfer and editing scales of 1 and 0.5 per T at unit proteins."
    )
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    accessible = parameter(0.5, within=(0, 1))
    transfer = parameter(1 / (U * T), nonnegative=True)
    editing = parameter(0.5 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * accessible * receptor * donor,
                per_cycle=[move(1, receptor, marked), move(1, donor, discharged)],
                publish_extent=True)
    resume = cycle(rate=editing * protease * marked,
                   per_cycle=[move(1, marked, receptor), form(1, sumo)],
                   publish_extent=True)


senp6 = cell.stock(nucleus, "active_senp6", U)
paused = cell.stock(nucleus, "rarb2_rar_sumo1_rxra", U)
pause = RxraPause(receptor=bound, marked=paused, donor=charged, discharged=free,
                  sumo=released, protease=senp6)
parts: tuple[Component, ...] = (
    pause,
    synthesis(senp6, 0.1 * U / T, source="Assume unit active abundance at steady supply."),
    degradation(senp6, 0.1 / T, source="Assume nuclear lifetime of 10 T as in l09_arf."),
)
start: dict[Stock, Quantity] = {senp6: 1 * U, paused: 0 * U}


# SENP6 (UniProt Q9GZR1) supplies the nucleus pool read by RxraPause.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SENP6", senp6, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
