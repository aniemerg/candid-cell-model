"""Golgi RAB1B recruits GBF1 for ARF1 exchange without an ARF1-GTP seed.

With an initially GDP-loaded switch, CYTH2 alone cannot bootstrap
recruitment. Supply free GBF1 and follow COPI capture versus GTP loss.
Count ternary in ARF1 totals, and both bound forms in GBF1 and RAB1B.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l11_arf1 import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiExchange(Component):
    source = (
        "Reactome R-HSA-6811411, PMC1924811 mammalian Rab1b-GBF1 "
        "interaction and COPI recruitment. Assume stable RAB1B nucleotide "
        "over this pulse, 1:1 docking and reversible ARF1-GDP capture. "
        "At 1 U partners match CYTH2 exchange scale of one turnover/T "
        "for each forward step. Assume 2 T residence without substrate "
        "or nucleotide. Lump GDP release with GTP loading and retain GEF. "
        "Share ARF1-GDP with CYTH2 at summed unit capture demand."
    )
    rab: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    catalytic = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(substrate, capacity=limit * substrate, grant=proportional)
    dock = cycle(rate=binding * rab * free,
                 per_cycle=[move(1, free, ready), spend(1, rab)])
    leave = cycle(rate=release * ready,
                  per_cycle=[move(1, ready, free), form(1, rab)])
    capture = cycle(rate=binding * ready * substrate,
                    per_cycle=[move(1, ready, ternary), spend(1, substrate)])
    abort = cycle(rate=release * ternary,
                  per_cycle=[move(1, ternary, ready), form(1, substrate)])
    exchange = cycle(rate=catalytic * ternary * donor,
                     per_cycle=[move(1, ternary, ready), form(1, product), move(1, donor, displaced)],
                     publish_extent=True)


rab = cell.stock(cytosol, "golgi_rab1b_gtp", U)
free = cell.stock(cytosol, "free_gbf1", U)
ready = cell.stock(cytosol, "golgi_rab1b_gtp_gbf1", U)
ternary = cell.stock(cytosol, "golgi_rab1b_gtp_gbf1_arf1_gdp", U)
route = GolgiExchange(rab=rab, free=free, ready=ready, ternary=ternary,
                      substrate=inactive, product=active, donor=gtp, displaced=gdp)
supply = synthesis(free, 0 * U / T, source="Optional initial GBF1 pulse only.")
loss = degradation(free, 0.1 / T, source="Assume free lifetime 10 T as for CYTH2.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {rab: 1 * U, free: 0 * U, ready: 0 * U, ternary: 0 * U}


# GBF1 (UniProt Q92538) supplies the cytosol pool read by GolgiExchange.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "GBF1", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
