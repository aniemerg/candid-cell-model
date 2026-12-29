"""Resolve a finite SRP route for the existing LAT2-dependent message.

For a cohort comparison, supply LAT2's surface message and turn off its
lumped completion. Compare 0.1 U and 0.5 U assembled SRP. Captured particles
retain a ribosome until handoff, then the docked ribosome finishes using
the same one-leucine convention as the lumped route. COPII sees only
completed material. Reference simulations keep the lumped route alone.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l11_copii, l11_lat2 as cargo, translation
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SRPTargeting(Component):
    source = (
        "R03 Q9UHB9 row 742093 (IMP, contributes to ribosome binding). "
        "PMID 30649417, human reconstituted SRP thermophoresis, nanomolar "
        "ribosome affinity with multiple contacts including SRP68/72. "
        "Model intact SRP with SRP54 recognizing cargo. Assume committed "
        "capture of an eligible chain followed by receptor handoff and "
        "rapid SRP recycling. Reactome 99 R-HSA-9988100, PMID 34020957. "
        "Bind one GTP to SRP54 before capture. Assume 1 T loading at "
        "unit GTP. Only the lumped handoff buffers receptor GTP. "
        "Affinity does not set the illustrative rates. At 0.5 U SRP, "
        "loaded capture and handoff each take about 0.5 T. Scale concurrent exits "
        "proportionally above a synthetic 4/T ceiling."
    )
    engaged: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    sharing = share(engaged, capacity=ceiling * engaged, grant=proportional)
    association = parameter(4 / (U * T), nonnegative=True)
    delivery = parameter(2 / T, nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=loading * available * donor,
                  per_cycle=[spend(1, available), spend(1, donor), form(1, primed)])
    capture = cycle(
        rate=association * primed * engaged,
        per_cycle=[spend(1, primed), spend(1, engaged), form(1, bound)],
        publish_extent=True,
    )
    handoff = cycle(
        rate=delivery * bound,
        per_cycle=[spend(1, bound), form(1, docked), form(1, available),
                   form(1, spent), form(1, pi)],
        publish_extent=True,
    )


class DockedCompletion(Component):
    source = (
        "Q9UHB9 GO:0006614. Pool completion and translocation using "
        "l11_lat2's 1/(U T) coefficient, explicit leucine and implicit "
        "other inputs. Ribosomes and cargo retain their existing handles."
    )
    docked: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(
        rate=turnover * leucine * docked,
        per_cycle=[spend(1, docked), spend(1, leucine), form(1, free), form(1, er)],
        publish_extent=True,
    )


available = cell.stock(cytosol, "assembled_srp", U)
primed = cell.stock(cytosol, "assembled_srp_gtp", U)
bound = cell.stock(cytosol, "srp_surface_cargo_80s", U)
docked = cell.stock(cytosol, "er_docked_surface_cargo_80s", U)
targeting = SRPTargeting(engaged=cargo.engaged, available=available, bound=bound, docked=docked,
                         primed=primed, donor=gtp, spent=gdp, pi=phosphate_c)
completion = DockedCompletion(
    docked=docked, leucine=cargo.leucine, free=translation.free, er=l11_copii.er,
)
parts: tuple[Component, ...] = (targeting, completion)
# Closed pulse of assembled particles. No net SRP biogenesis or loss during transit.
start: dict[Stock, Quantity] = {available: 0 * U, primed: 0 * U, bound: 0 * U, docked: 0 * U}
