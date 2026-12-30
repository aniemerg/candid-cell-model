"""Q9NVP2. Can histone delivery prolong RBBP4 occupancy on CAF-1?

Select nuclear ASF1B with H3.1-H4 (doi:10.1038/s12276-023-01145-3).
Human CAF-1 structures PMID 37616371 support a single heterodimer
per CHAF1A:CHAF1B:RBBP4 and dimeric loading before deposition.
Allow RBBP4 exchange only while empty. Assume permissive deposition
sites, implicitly including PCNA. Supply a fixed subset of K9-free
dimers instead of their equivalent deposited H3 sites. Omit other
marks and any replication progression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l07_nurd_core import rbbp4
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CafAssembly(ProteoglycanRetention):
    source = "Assume one p48 site per p150:p60 pair and 2 T residence at unit association."


class DimerSupply(Component):
    source = "Assume HIRA-like 1 T encounters and concerted deposition at unit loaded CAF-1."
    factor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    pass_on = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * factor * dimer, per_cycle=[move(1, factor, held), spend(1, dimer)])
    handoff = cycle(rate=pass_on * held * empty,
                    per_cycle=[move(1, held, factor), move(1, empty, loaded)])
    deposit = cycle(rate=pairing * loaded * loaded, per_cycle=[
        move(2, loaded, empty), form(2, deposited),
    ], publish_extent=True)


free, dimer, held, scaffold, empty, loaded = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_asf1b", "soluble_h31_h4", "asf1b_h31_h4", "chaf1a_chaf1b", "caf1_empty", "caf1_h31_h4",
))
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=free).named("asf1b_access"),
    RemodelerAccess(pool=empty).named("caf1_access"),
    CafAssembly(core=scaffold, partner=rbbp4, bound=empty, off=0.5 / T),
    DimerSupply(factor=free, dimer=dimer, held=held, empty=empty, loaded=loaded, deposited=k9_free),
    synthesis(free, 0 * U / T, source="Optional nuclear ASF1B delivery."),
    degradation(free, 0.1 / T, source="Borrow HIRIP3 free lifetime of 10 T."),
)
# Compare NuRD core formation at fixed RBBP4 across ASF1B pulses.
# Each empty or loaded CAF-1 retains one RBBP4. Dimer, held and
# loaded count one H3.1-H4 each. Each deposition restores two sites.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# ASF1B (UniProt Q9NVP2, GO:0140713) supplies the nucleus pool read by DimerSupply.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_asf1b = measured_lifetime("ASF1B", free)
parts = life_asf1b.renew(parts)
start.update(life_asf1b.start)
expression_birth = expression_sources.replace_supply(
    parts, "ASF1B", life_asf1b.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
