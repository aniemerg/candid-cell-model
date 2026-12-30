"""Resolve one encounter with TTL before a dimer rejoins the assembly pool.

Q8NG68 GO:0004835 RHEA:17605. PMID 22020298, Xenopus TTL and tubulin
binding analyses, motivates assembly exclusion while bound. Assume
unmodified escapees can also assemble. After release the existing soluble
pool ignores tyrosination, so use ligation extent to count restored ends.
With a detyrosinated pulse, compare finite versus zero ligation at fixed
capture. Follow IFT74 delivery and Tyr-tRNA charging. Each captured dimer
is bound or released once, and each successful release costs one L-Tyr
and one ATP, returning ADP plus phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailRepair(Component):
    source = (
        "Assume equal initial capture and escape hazards at unit TTL, each "
        "matching IFT74 basal 0.5/T polymer capture. At unit Tyr and ATP "
        "assume four ligations per unproductive release. Protect occupied "
        "enzyme from turnover, limiting free allocation to one pool per T."
    )
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bypass = flow(source=incoming, target=released, rate=escape * incoming, publish_total=True)
    capture = cycle(rate=binding * enzyme * incoming,
                    per_cycle=[spend(1, incoming), move(1, enzyme, bound)], publish_extent=True)
    dissociate = cycle(rate=off * bound,
                       per_cycle=[move(1, bound, enzyme), form(1, released)], publish_extent=True)
    ligate = cycle(rate=activity * bound * tyr * atp,
                   per_cycle=[move(1, bound, enzyme), form(1, released), spend(1, tyr),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "free_ttl", U)
incoming = cell.stock(cytosol, "incoming_detyrosinated_dimer", U)
bound = cell.stock(cytosol, "ttl_dimer", U)
repair = TailRepair(enzyme=active, incoming=incoming, bound=bound, released=soluble,
                    tyr=l_tyr, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume steady arrival at 1 U free TTL.")
loss = degradation(active, 0.05 / T, source="Assume 20 T free lifetime longer than one encounter.")
parts: tuple[Component, ...] = (repair, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, incoming: 0 * U, bound: 0 * U}


# TTL (UniProt Q8NG68, RHEA:17605) supplies the cytosol pool read by TailRepair.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "TTL", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
