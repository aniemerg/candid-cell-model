"""Compare added asparagine at fixed bicarbonate and glutamine supply.

Hydrolysis splits two nitrogens between aspartate and ammonium. CAD combines
one aspartate and one bicarbonate carbon with glutamine amide nitrogen.
Stop at dihydroorotate. Water and proton exchange remain implicit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l08_slc12a9 import released
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AsparagineHydrolysis(Component):
    source = (
        "Q86U10 rows 514368, 514388 Reactome cytosolic assignment, "
        "alternative mitochondrial localization in Human-GEM MAR03862. "
        "ASNasedb 1-5-15 human ASPG allostery, reported S0.5 11.5 mM. "
        "Illustrative quadratic response with local 1 U per mM mapping. "
        "Assume maximum 1/T, no inference of physiological sufficiency."
    )
    enzyme: Stock = reads_amount(U)
    asn: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    midpoint = parameter(11.5 * U, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * asn * asn / (midpoint * midpoint + asn * asn),
        per_cycle=[spend(1, asn), form(1, asp), form(1, ammonium)], publish_extent=True,
    )


class PyrimidineEntry(Component):
    source = (
        "Human CAD P27708 EC 6.3.5.5, 2.1.3.2 and 3.5.2.3. Pool "
        "carbamoyl phosphate synthesis, transfer and cyclization. Linear "
        "low-supply factors, ATP counted twice with one limiting binding "
        "step. Assume 0.5 completions/T at unit substrates per CAD to "
        "request 1 U ATP/T. Cap donor access at twice unit turnover."
    )
    enzyme: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    asp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    carbon_access = share(carbon, capacity=ceiling * carbon, grant=proportional)
    nitrogen_access = share(gln, capacity=ceiling * gln, grant=proportional)
    activity = parameter(0.5 / (U * U * U * U * T), nonnegative=True)
    synthesize = cycle(
        rate=activity * enzyme * asp * carbon * gln * atp,
        per_cycle=[spend(1, asp), spend(1, carbon), spend(1, gln), spend(2, atp),
                   form(1, product), form(1, glu), form(2, adp), form(2, pi)], publish_extent=True,
    )


asn = cell.stock(cytosol, "asparagine", U)
asp = cell.stock(cytosol, "aspartate", U)
aspg = cell.stock(cytosol, "active_aspg", U)
cad = cell.stock(cytosol, "active_cad", U)
dho = cell.stock(cytosol, "dihydroorotate", U)
cleavage = AsparagineHydrolysis(enzyme=aspg, asn=asn, asp=asp, ammonium=released)
entry = PyrimidineEntry(enzyme=cad, gln=glutamine, glu=glutamate, carbon=bicarbonate,
                        asp=asp, atp=atp_c, adp=adp_c, pi=phosphate_c, product=dho)
parts: tuple[Component, ...] = (
    cleavage, entry,
    synthesis(aspg, 0.05 * U / T, source="Assume effective supply balancing 1 U ASPG."),
    degradation(aspg, 0.05 / T, source="Assume 20 T lifetime of ASPG."),
    synthesis(cad, 0.05 * U / T, source="Assume effective assembly balancing 1 U active CAD."),
    degradation(cad, 0.05 / T, source="Assume 20 T lifetime of CAD."),
)
start: dict[Stock, Quantity] = {aspg: 1 * U, cad: 1 * U, asn: 0 * U, asp: 0 * U, dho: 0 * U}


# CAD (UniProt P27708, RHEA:18633) supplies the cytosol pool read by PyrimidineEntry.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CAD", cad, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
