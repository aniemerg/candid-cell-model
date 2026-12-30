"""Q14147, PMID 25220460 human cells. DHX34 promotes UPF2
recruitment and release of termination factors. Resolve the
ATP-dependent route alongside the existing permissive handoff.
Preserve eRF1 hydroxylation status and the EJC-associated message.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_surf as surf
from runs.contributions.l05_upf3a import upf2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class SurveillanceTransition(Component):
    source = (
        "Assume the optional resolved UPF2 fraction can exchange between "
        "UPF3 paralog routes. Lump SMG1C and DHX34 recruitment at the "
        "unit-input SURF encounter scale. Release both eRFs and UPF2 "
        "after one effective ATP hydrolysis, independent of the later "
        "SMG1 kinase debit. Assume 1 T residence at unit ATP and UPF2."
    )
    intermediate: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    turnover = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * intermediate * kinase * helicase,
                 per_cycle=[move(1, intermediate, occupied), spend(1, kinase), spend(1, helicase)])
    abort = cycle(rate=release * occupied,
                  per_cycle=[move(1, occupied, intermediate), form(1, kinase), form(1, helicase)])
    commit = cycle(rate=capture * occupied * adaptor,
                   per_cycle=[move(1, occupied, recruited), spend(1, adaptor)])
    remodel = cycle(rate=turnover * recruited * atp,
                    per_cycle=[move(1, recruited, docked), move(1, atp, adp), form(1, pi),
                               form(1, first), form(1, third), form(1, adaptor), form(1, helicase)])


active = cell.stock(cytosol, "active_dhx34", U)
# DHX34 (UniProt Q14147, RHEA:13065) supplies the cytosol pool read by
# SurveillanceTransition.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "DHX34", active, 0 * U / T,
    source='Optional pulse of competent cytosolic DHX34.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    Access(pool=active).named("dhx34_access"),
    Access(pool=upf2).named("upf2_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Match SMG1C 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
for name, incoming, factor in (
    ("plain", surf.plain, surf.erf.free),
    ("hydroxylated", surf.hydroxylated, surf.erf.modified),
):
    held = cell.stock(cytosol, f"dhx34_surf_{name}", U)
    committed = cell.stock(cytosol, f"dhx34_surf_upf2_{name}", U)
    start.update({held: 0 * U, committed: 0 * U})
    parts += (
        Access(pool=incoming).named(f"surf_input_{name}_access"),
        Access(pool=held).named(f"surf_held_{name}_access"),
        SurveillanceTransition(
            intermediate=incoming, kinase=surf.nmd.active, helicase=active, occupied=held,
            adaptor=upf2, recruited=committed, first=factor, third=surf.erf3,
            docked=surf.downstream.docked, atp=atp_c, adp=adp_c, pi=phosphate_c,
        ).named(f"dhx34_{name}"),
    )
start.update(expression_birth.start)
