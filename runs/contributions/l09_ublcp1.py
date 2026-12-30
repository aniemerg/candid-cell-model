"""Q8WVY7 RHEA:20629. PMID 21949367 nuclear proteasome inhibition.
PMID 28539385 identifies free regulatory particle Rpt1 as substrate
via Rpn1 and impaired assembly. Track each released RP with its
matched core as one capacity equivalent, without exchanging subunits.
Free + occupied across clients + ready + impaired is conserved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearReassembly(Component):
    source = (
        "Assume one labile phosphate per ready Rpt1, water buffered "
        "and rapid Pi equilibration through pores. Pulse window omits "
        "rephosphorylation. Idle complexes release one matched set per "
        "10 T and reassemble in 1 T on average, favoring assembly. "
        "At unit enzyme dephosphorylation competes equally with assembly."
    )
    assembled: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    impaired: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    release = parameter(0.1 / T, nonnegative=True)
    restore = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    separate = cycle(rate=release * assembled, per_cycle=[move(1, assembled, ready)])
    join = cycle(rate=restore * ready, per_cycle=[move(1, ready, assembled)])
    strip = cycle(rate=hydrolysis * enzyme * ready,
                  per_cycle=[move(1, ready, impaired), form(1, pi)])


enzyme = cell.stock(nucleus, "active_ublcp1", U)
ready = cell.stock(nucleus, "matched_rp_core_phospho_rpt1", U)
impaired = cell.stock(nucleus, "matched_rp_core_dephospho_rpt1", U)
parts: tuple[Component, ...] = (
    NuclearReassembly(assembled=nuclear_slots, ready=ready, impaired=impaired,
                      enzyme=enzyme, pi=phosphate_c),
    Access(pool=ready).named("phospho_rpt1_access"),
    synthesis(enzyme, 0 * U / T, source="Conditional pulse of nuclear UBLCP1."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T lifetime matching idle release."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, ready: 0 * U, impaired: 0 * U}


# UBLCP1 (UniProt Q8WVY7, RHEA:20629) supplies the nucleus pool read by NuclearReassembly.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "UBLCP1", enzyme, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
