"""Q7L8W6 RHEA:19753, PMID 23169644. Use the human DPH6
assignment for the terminal diphthine amidation on a finite cytosolic
eEF2 cohort. No rate inferred from heterologous data. Count one ATP
to AMP and PPi, one ammonium nitrogen retained per mature factor,
protons buffered. Assume 1/T completion at unit partner stocks as
for other terminal maturation steps. Hold earlier processing implicit.

Replace equal starting mature eEF2 with this pending cohort and
compare translocation with eIF5A2-assisted transfer at matched
ammonium. The pending pool is reserved until maturation without
claiming earlier forms lack activity. Count each factor in pending,
free, engaged and spent states with turnover only in l06_eef2."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l06_eef2 import active as mature
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_upb1 import ammonium
from runs.contributions.l05_dtd1 import amp, ppi


class FactorAmidation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    mature_factor = cycle(
        rate=activity * active * pending * atp * ammonium,
        per_cycle=[move(1, pending, mature), move(1, atp, amp),
                   spend(1, ammonium), form(1, ppi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_dph6", U)
pending = cell.stock(cytosol, "diphthine_eef2", U)
reaction = FactorAmidation(
    active=active,
    pending=pending,
    mature=mature,
    atp=atp_c,
    ammonium=ammonium,
    amp=amp,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    pending: 0 * U,
}


# DPH6 (UniProt Q7L8W6, RHEA:19753) supplies the cytosol pool read by FactorAmidation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "DPH6", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
