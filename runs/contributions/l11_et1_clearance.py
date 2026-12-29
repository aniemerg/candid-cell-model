"""Conditional endothelial clearance of released ET-1.
Compare free ligand and MYOF access to dynamin with a cavin pulse.
Track ligand and receptor together through uptake. A neck contains
one cavin patch and loaded dynamin. Internal retains only the patch
and ligand-receptor pair. Stop before lysosomal proteolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_cavin2 import coat, mobile, partner
from runs.contributions.l05_ednrb import occupied
from runs.contributions.l09_serpinb13 import loaded, idle, gdp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaveolarClearance(Component):
    source = (
        "PMID 22457360 endothelial ET-B caveolar entry requires dynamin. "
        "PMID 12972292 persistent lysosomal ligand binding in transfected "
        "cells. Select endothelial cohort with caveolin-1 permissive. "
        "Assume one ligand-receptor pair per cavin patch, rapid capture "
        "at unit partners, one representative DNM2 GTP per scission, "
        "1 T fission and 2 T sorting. Recycle two CAVIN1 and one "
        "CAVIN2 per patch. Water buffered. Ignore receptor clipping."
    )
    occupied: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    neck: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    fission = parameter(1 / T, nonnegative=True)
    sorting = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=capture * occupied * coat * motor,
                   per_cycle=[move(1, occupied, neck), spend(1, coat), spend(1, motor)])
    bud = cycle(rate=fission * neck,
                per_cycle=[move(1, neck, internal), form(1, idle), form(1, gdp), form(1, pi)], publish_extent=True)
    sort = cycle(rate=sorting * internal, per_cycle=[move(1, internal, retained), form(2, one), form(1, two)])


neck, entered, retained = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "caveolar_dnm2_et1_ednrb", "internal_caveolar_et1_ednrb", "lysosomal_et1_ednrb",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("ednrb_escape_or_uptake"),
    CaveolarClearance(occupied=occupied, coat=coat, motor=loaded, neck=neck, internal=entered,
                       retained=retained, idle=idle, gdp=gdp, pi=phosphate_c, one=mobile, two=partner),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
