"""Optional GTPBP1 route competes with eEF1A1 for Trp-tRNA and a
matching A site. Count delayed complexes toward ribosomes, tRNA, bound
GDP and enzyme. Follow delivery into the Q-sensitive cohort. A delay
does not designate a damaged particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_wars1 import charged, waiting, empty
from runs.contributions.l06_queuine import engaged
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class DelayedAccommodation(Component):
    source = (
        "O00178 PMID 30108131 reconstituted mammalian elongation. "
        "Borrow delayed accommodation after cognate hydrolysis. Assume "
        "Trp applicability, 1 T capture and recognition at unit inputs, "
        "2/T shared access and 4 T post-hydrolysis residence. Lump GDP "
        "release into productive exit and protect occupied factor."
    )
    enzyme: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    next_site: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    factors = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    acceptors = share(charged, capacity=ceiling * charged, grant=proportional)
    sites = share(waiting, capacity=ceiling * waiting, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    recognize = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * charged * gtp,
                 per_cycle=[move(1, enzyme, loaded), spend(1, charged), spend(1, gtp)])
    hydrolyze = cycle(rate=recognize * loaded * waiting,
                      per_cycle=[move(1, loaded, held), spend(1, waiting), form(1, pi)],
                      publish_extent=True)
    advance = cycle(rate=release * held, per_cycle=[move(1, held, enzyme), form(1, gdp),
                    form(1, empty), form(1, next_site)], publish_extent=True)


active = cell.stock(cytosol, "active_gtpbp1", U)
loaded = cell.stock(cytosol, "gtpbp1_gtp_trp_trna", U)
held = cell.stock(cytosol, "gtpbp1_gdp_trp_80s", U)
# GTPBP1 (UniProt O00178, RHEA:19669) supplies the cytosol pool read by
# DelayedAccommodation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "GTPBP1", active, 0 * U / T,
    source='Conditional active factor pulse only.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    DelayedAccommodation(enzyme=active, charged=charged, loaded=loaded, waiting=waiting,
                         held=held, next_site=engaged, empty=empty, gtp=gtp, gdp=gdp, pi=phosphate_c),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow WARS1 20 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, loaded: 0 * U, held: 0 * U}
start.update(expression_birth.start)
