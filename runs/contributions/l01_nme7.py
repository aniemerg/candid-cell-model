"""Does NME7 on recruited gamma-tubulin alter IFT74 dimer supply?

Compare unit and 2.5-fold relative nucleation on occupied templates.
Each occupied ring removes fourteen gamma-tubulin equivalents from the
BRSK1 route and replaces their capture flux. Only alpha/beta dimers
enter polymer. No separate gamma-tubulin kinase reaction presumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l05_brsk1 import localized, capture
from runs.contributions.l06_ift74 import soluble, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RingActivation(Component):
    source = (
        "Q9Y5B8, PMID 24807905. PMC8325954 contrasts a 2.5-fold gain "
        "in one nucleation assay with no significant increase in another. "
        "Use the former as a sensitivity case only. PMID 38609661 gives "
        "14 gamma-tubulins per human ring. Assume recruited material "
        "represents assembled rings, one active NME7 per ring, 1 T "
        "association at unit NME7 and 2 T dwell. Do not assign a "
        "phosphorylation substrate from the binding evidence."
    )
    enzyme: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    gain = parameter(2.5, nonnegative=True)
    bind = cycle(rate=association * enzyme * gamma / 14,
                 per_cycle=[spend(1, enzyme), spend(14, gamma), form(1, occupied)])
    release = cycle(rate=off * occupied,
                    per_cycle=[spend(1, occupied), form(14, gamma), form(1, enzyme)])
    grow = flow(source=dimers, target=lattice,
                rate=capture.gain * 14 * occupied * gain * dimers, publish_total=True)


active = cell.stock(cytosol, "centrosomal_active_nme7", U)
bound = cell.stock(cytosol, "nme7_gamma_tubulin_ring", U)
route = RingActivation(enzyme=active, gamma=localized, occupied=bound, dimers=soluble, lattice=polymer)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional active NME7 supply pulse."),
    degradation(active, 0.1 / T, source="Borrow the BRSK1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}


# NME7 (UniProt Q9Y5B8, RHEA:17989) supplies the cytosol pool read by RingActivation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "NME7", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
