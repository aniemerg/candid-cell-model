"""Resolve RLP24 exchange on selected NMD3 export particles.

Q9UHA3 PMID 32669547. Human cryo-EM doi:10.1038/s41467-025-58894-0
supports cytoplasmic removal by SPATA5:SPATA5L1:C1orf109:CINP.
Count one assembled ATPase complex as a unit. Following UniProt's
proposed substitution, assume RPL24 fills the vacated position before
LSG1 recruitment. Account for earlier RSL24D1 association at transit.
The other transit route leaves this exchange implicit.

Apply a positive NMD3 diversion and compare XPO1 demand and LSG1
completion across RSL24D1 and RPL24 inputs. Count one pre-60S and
NMD3 in each intermediate, one RLP24 until extraction, and one Ran
and XPO1 until stripping. Track one incorporated RPL24 per handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l05_nmd3 as route, l08_cby1 as pore
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PlaceholderExchange(Component):
    source = (
        "Borrow NMD3 basal transit at unit RLP24. Assume a minimum "
        "one ATP cost per extraction, rapid RLP24 reimport and 1 T "
        "mean extraction and RPL24 loading delays at unit partners."
    )
    loaded: Stock = reads_amount(U)
    placeholder: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    removal = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = cycle(rate=pore.route.transit * loaded * receptor * ran * placeholder / (1 * U),
                    per_cycle=[move(1, loaded, arrived), spend(1, receptor), spend(1, ran), spend(1, placeholder)])
    strip = cycle(rate=pore.route.stripping * ranbp2 * arrived,
                  per_cycle=[move(1, arrived, held), form(1, stripped)])
    extract = cycle(rate=removal * motor * held * atp,
                    per_cycle=[move(1, held, empty), form(1, placeholder), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)
    fill = cycle(rate=binding * protein * empty,
                 per_cycle=[move(1, empty, delivered), spend(1, protein)], publish_extent=True)


placeholder = cell.stock(nucleus, "free_rsl24d1", U)
motor, protein, arrived, held, empty = (cell.stock(cytosol, name, U) for name in (
    "assembled_spata5_motor", "free_rpl24", "xpo1_ran_nmd3_rlp24", "nmd3_rlp24", "nmd3_without_el24",
))
parts: tuple[Component, ...] = (
    PlaceholderExchange(loaded=route.loaded, placeholder=placeholder, receptor=pore.xpo1,
                        ran=pore.ran_gtp, arrived=arrived, stripped=pore.stripped, ranbp2=pore.ranbp2,
                        held=held, motor=motor, atp=atp_c, adp=adp_c, pi=phosphate_c, empty=empty,
                        protein=protein, delivered=route.ddx.release.particle),
    Access(pool=placeholder).named("rlp24_access"),
    Access(pool=protein).named("rpl24_access"),
    *(rule for stock in (placeholder, motor, protein) for rule in (
        synthesis(stock, 0 * U / T, source="Optional arrival including motor assembly."),
        degradation(stock, 0.1 / T, source="Borrow LSG1 free lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (placeholder, motor, protein, arrived, held, empty)}


# RPL24 (UniProt P83731, GO:0003735) supplies the cytosol pool read by PlaceholderExchange.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_rpl24 = measured_lifetime("RPL24", protein)
parts = life_rpl24.renew(parts)
start.update(life_rpl24.start)
expression_birth = expression_sources.replace_supply(
    parts, "RPL24", life_rpl24.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# RSL24D1 (UniProt Q9UHA3, GO:0003735) supplies the nucleus pool read by
# PlaceholderExchange.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_rsl24d1 = expression_sources.replace_supply(
    parts, "RSL24D1", placeholder, route="nuclear", existing_message=True,
)
parts = expression_birth_rsl24d1.parts
start.update(expression_birth_rsl24d1.start)
