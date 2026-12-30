"""Q13823, PMID 26203195 and human NMD3 structures PMID 32669547.
Transfer the yeast Nug2 and Rea1 checkpoint (PMC3880858) to a
conditional human GNL2 and MDN1 branch. Assume prior GTPBP4 exit
and lump assembly intermediates until GNL2 recruitment. NMD3
can enter only after GNL2 release on this route.

For a resolved cohort set l04_ddx55 transit and l05_nmd3 diversion
to zero and exit_rate here to 1/(U T). Vary GNL2 and follow XPO1 use.
Count one particle throughout and one GTP in occupied. Each entry
returns GTPBP4 with its usual GTP cost. Remodeling costs one further
GTP plus one ATP minimum, with other MDN1 partners permissive.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l04_ddx55 as d, l05_nmd3 as export
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Gnl2Checkpoint(Component):
    source = "Borrow 1 T unit-input engagement and DDX55 1 T remodeling at 0.25 U MDN1 and 1 U ATP."
    ready: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    nmd3: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exit_rate = parameter(0 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    remodeling = parameter(4 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    depart = cycle(rate=exit_rate * ready * gtp,
                   per_cycle=[move(1, ready, cargo), form(1, returned), move(1, gtp, gdp), form(1, pi)])
    engage = cycle(rate=binding * cargo * factor * gtp,
                   per_cycle=[move(1, cargo, occupied), spend(1, factor), spend(1, gtp)])
    release = cycle(rate=remodeling * occupied * motor * atp,
                    per_cycle=[move(1, occupied, cleared), form(1, factor), form(1, gdp),
                               move(1, atp, adp), form(2, pi)], publish_extent=True)
    recruit = cycle(rate=capture * cleared * nmd3,
                    per_cycle=[move(1, cleared, loaded), spend(1, nmd3)], publish_extent=True)


cargo, factor, occupied, motor, cleared = (cell.stock(nucleus, name, U) for name in (
    "pre60s_waiting_gnl2", "free_gnl2", "gnl2_gtp_pre60s", "available_mdn1", "pre60s_after_gnl2",
))
parts: tuple[Component, ...] = (
    Gnl2Checkpoint(ready=d.ready, returned=d.late.active, cargo=cargo, factor=factor, occupied=occupied,
                   motor=motor, cleared=cleared, nmd3=d.adapter, loaded=export.loaded,
                   gtp=d.donor.gtp, gdp=d.donor.gdp, atp=d.energy.atp_c, adp=d.energy.adp_c,
                   pi=d.ions.phosphate_c),
    Access(pool=factor).named("gnl2_access"),
    *(rule for s in (factor, motor) for rule in (
        synthesis(s, 0 * U / T, source="Optional nuclear factor supply."),
        degradation(s, 0.1 / T, source="Borrow free DDX55 lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, factor, occupied, motor, cleared)}


# GNL2 (UniProt Q13823, GO:0005730) supplies the nucleus pool read by Gnl2Checkpoint.
# PMID 21495629 supports importin-beta binding. Assume direct KPNB1 delivery of this cohort
# and leave the weaker alpha interaction implicit. Entry needs the initially empty KPNB1
# pool and nuclear Ran-GTP. Count each completed chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_gnl2 = measured_lifetime("GNL2", factor)
parts = life_gnl2.renew(parts)
start.update(life_gnl2.start)
expression_birth = expression_sources.replace_supply(
    parts, "GNL2", life_gnl2.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# MDN1 (UniProt Q9NU22, GO:0000027) supplies the nucleus pool read by Gnl2Checkpoint.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
life_mdn1 = measured_lifetime("MDN1", motor)
parts = life_mdn1.renew(parts)
start.update(life_mdn1.start)
expression_birth_mdn1 = expression_sources.replace_supply(
    parts, "MDN1", life_mdn1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth_mdn1.parts
start.update(expression_birth_mdn1.start)
