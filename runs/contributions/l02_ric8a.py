"""Q9NPQ8 PMIDs 25074811 and 28119500, PMC6610710. Select
nascent G alpha q and a nucleotide-free RIC8A intermediate. Assume
GTP-triggered release followed by hydrolysis before receptor access,
keeping biosynthetic GTP-bound protein separate from PLC effectors.
Use the existing GNAQ convention of implicit beta-gamma and membrane
targeting. Compare CCKBR-driven PLC use at equal new GNAQ translation.
One guanine equivalent passes from GTP through released GNAQ into
the shared GDP-bound state, returning one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import translation as tr
from runs.contributions.l09_mrgprx4 import resting, gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GqMaturation(Component):
    source = (
        "Assume 1 T capture and GTP loading at unit amounts. Borrow "
        "basal Gq hydrolysis 0.25/T. No receptor-independent exchange "
        "on previously matured G proteins in this route."
    )
    free: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    fold = cycle(rate=encounter * free * chain,
                 per_cycle=[move(1, chain, held), spend(1, free)])
    release = cycle(rate=encounter * held * nucleotide,
                    per_cycle=[move(1, held, released), spend(1, nucleotide), form(1, free)])
    hydrolyze = cycle(rate=reset * released,
                      per_cycle=[move(1, released, ready), form(1, pi)], publish_extent=True)


message, busy, chain, free, held, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "gnaq_template", "gnaq_translating", "gnaq_unfolded", "free_ric8a", "ric8a_gnaq", "new_gnaq_gtp",
))
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("gnaq_translation"),
    GqMaturation(free=free, chain=chain, held=held, nucleotide=gtp, released=released,
                 ready=resting, pi=phosphate_c),
    Access(pool=free).named("ric8a_access"),
    Access(pool=chain).named("nascent_gnaq_access"),
    synthesis(free, 0.1 * U / T, source="Assume unit steady free RIC8A before client arrival."),
    degradation(free, 0.1 / T, source="Assume 10 T free chaperone lifetime."),
    degradation(chain, 0.5 / T, source="Assume short 2 T lifetime while unprotected."),
)
start: dict[Stock, Quantity] = {s: (1 if s is free else 0) * U for s in states}


# RIC8A (UniProt Q9NPQ8, GO:0001965) supplies the cytosol pool read by GqMaturation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_ric8a = measured_lifetime("RIC8A", free)
parts = life_ric8a.renew(parts)
start.update(life_ric8a.start)
expression_birth = expression_sources.replace_supply(
    parts, "RIC8A", life_ric8a.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
