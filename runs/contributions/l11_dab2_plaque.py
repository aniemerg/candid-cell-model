"""DAB2 captures conducting Cx43 pairs for inward MYO6 transport.

At fixed contact supply compare neighbor potassium exchange and p62
capture with and without available coats. Count twelve chains in each
coated or moving unit. Coated and neck retain one l11_ldl_clasp ready unit each. Neck also holds a DNM1 team,
moving retains one MYO6 carrier. Keep basal l09_annular entry separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_annular import plaque, internal
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_dnm1 import active as dynamin
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dab2 import pit
from runs.contributions.l11_ldl_clasp import ready
from runs.contributions.l11_myosin import internal as carrier
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlaqueSelection(Component):
    source = (
        "Reactome R-HSA-196026 PMID 17108328 paired-cell imaging supports "
        "DAB2, clathrin, dynamin, actin and MYO6. Approximate plaque by "
        "one paired unit, nonconducting while invaginated. Use available "
        "DAB2 coat equivalents and LDL clasp binding, escape and 2/T "
        "access. R-HSA-196017 DNM1 recruitment. Borrow AMPH neck "
        "residence and one representative GTP per scission during "
        "handoff to an available internal carrier. Use MYO6 0.8/T "
        "movement at unit tracks and one pooled ATP per delivery. "
        "Hepatocyte subunit lifetimes do not determine coat occupancy."
    )
    junction: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    team: Stock = reads_amount(U)
    neck: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    annular: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    contacts = share(junction, capacity=limit * junction, grant=proportional)
    exits = share(coated, capacity=limit * coated, grant=proportional)
    neck_access = share(neck, capacity=limit * neck, grant=proportional)
    scission = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    travel = parameter(0.8 / (U * U * T), nonnegative=True)
    capture = cycle(rate=association * ready * junction,
                    per_cycle=[move(1, junction, coated), spend(1, ready)], publish_extent=True)
    abort = cycle(rate=release * coated, per_cycle=[move(1, coated, junction), form(1, ready)])
    recruit = cycle(rate=association * coated * team,
                    per_cycle=[move(1, coated, neck), spend(1, team)], publish_extent=True)
    detach = cycle(rate=release * neck, per_cycle=[move(1, neck, coated), form(1, team)])
    load = cycle(rate=scission * neck * carrier * gtp,
                 per_cycle=[move(1, neck, moving), spend(1, carrier), form(1, released), form(1, adaptor),
                            form(1, team), move(1, gtp, gdp), form(1, pi)], publish_extent=True)
    arrive = cycle(rate=travel * moving * tracks * atp,
                   per_cycle=[move(1, moving, annular), form(1, carrier), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


coated = cell.stock(cytosol, "dab2_coated_cx43_pair", U)
neck = cell.stock(cytosol, "dnm1_dab2_cx43_neck", U)
moving = cell.stock(cytosol, "myo6_annular_cx43", U)
parts: tuple[Component, ...] = (
    PlaqueSelection(junction=plaque, ready=ready, coated=coated, released=competent, adaptor=pit,
                    team=dynamin, neck=neck, gtp=gtp, gdp=gdp,
                    carrier=carrier, moving=moving, tracks=filament, annular=internal,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {neck: 0 * U, coated: 0 * U, moving: 0 * U}
