"""Compare RPS9 chaperone access and NMD3 passage at matched NPM1.
Count one effective NPM1 unit in mixed contacts, two in self contacts.
Only mobile NPM1 participates in rapid shuttling in this limiting case.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_nmd3 import npm1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NucleolarContacts(Component):
    source = (
        "PMID 30498217 in vitro NPM1-SURF6 droplets. Represent "
        "heterotypic and homotypic contacts in an existing condensate "
        "by exchanging effective sites, without molecular stoichiometry "
        "or phase thresholds. Assume fixed crowding and a mobile pool "
        "shared with shuttling. Borrow RPS9 1 T capture and residence "
        "at unit partners, correcting for unordered self pairs."
    )
    mobile: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * mobile * scaffold,
                    per_cycle=[move(1, mobile, mixed), spend(1, scaffold)], publish_extent=True)
    depart = cycle(rate=release * mixed, per_cycle=[move(1, mixed, mobile), form(1, scaffold)])
    associate = cycle(rate=0.5 * binding * mobile * mobile,
                      per_cycle=[spend(2, mobile), form(1, paired)])
    separate = cycle(rate=release * paired, per_cycle=[spend(1, paired), form(2, mobile)])


free, mixed, paired = (
    cell.stock(nucleus, name, U) for name in ("available_surf6", "npm1_surf6_contacts", "npm1_self_contacts")
)
parts: tuple[Component, ...] = (
    NucleolarContacts(mobile=npm1, scaffold=free, mixed=mixed, paired=paired),
    Access(pool=free).named("surf6_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear SURF6 sites, active fraction unknown."),
    degradation(free, 0.1 / T, source="Match free NPM1 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, mixed, paired)}


# SURF6 (UniProt O75683, GO:0140693) supplies the nucleus pool read by NucleolarContacts.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SURF6", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
