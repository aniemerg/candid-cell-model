"""Q9H9Y4 RHEA:19669. PMC6002695 yeast Rpb3 assembly and
human subunit interaction assays motivate a GPN2-assisted RPB12
branch. Assume RPAP1 permissive. Supply the l04_polr2j partner
set missing RPB12 in place of an intact set. Count one POLR2L
loaded and transferred to a preformed C/J pair. One effective GTP
hydrolysis on release, by analogy with l08_gpn3, is a hypothesis,
not a measured human GPN2 stoichiometry. Assume unit-input 1/T
capture and completion, rapid nucleotide exchange and buffered
water. Compare waiting GPN1/GPN3 clients at equal B and I input."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move, share, proportional
from runs.contributions.l04_polr2j import pair, remainder
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c


class RpbTwelveDelivery(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    twelfth: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    others: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    completion = parameter(1 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    free_access = share(active, capacity=ceiling * active, grant=proportional)
    bound_access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    capture = cycle(rate=association * active * twelfth,
                    per_cycle=[move(1, active, loaded), spend(1, twelfth)])
    escape = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, active), form(1, twelfth)])
    commit = cycle(rate=completion * loaded * pair * others * gtp,
                   per_cycle=[move(1, loaded, active), spend(1, pair), move(1, others, remainder),
                              move(1, gtp, gdp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "free_gpn2", U)
twelfth = cell.stock(cytosol, "free_polr2l", U)
loaded = cell.stock(cytosol, "gpn2_polr2l", U)
others = cell.stock(cytosol, "pol_ii_sets_missing_rpb2_3_9_11_12", U)
reaction = RpbTwelveDelivery(
    active=active,
    twelfth=twelfth,
    loaded=loaded,
    others=others,
    pair=pair,
    remainder=remainder,
    gtp=gtp,
    gdp=gdp,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    twelfth: 0 * U,
    loaded: 0 * U,
    others: 0 * U,
}


# GPN2 (UniProt Q9H9Y4, RHEA:19669) supplies the cytosol pool read by RpbTwelveDelivery.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GPN2", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
