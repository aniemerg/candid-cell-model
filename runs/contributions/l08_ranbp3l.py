"""Q86VV4, PMID 25755279. RANBP3L exports dephosphorylated BMP
Smads including SMAD8 (human SMAD9, O15198) in a Ran-dependent manner. PMID 16931515 supports direct SMAD1
dephosphorylation by PPM1A. Separate loss of the phosphorylated
complex from recovery of reusable cytosolic SMAD1.

Only the nuclear 2:1 complex free of CBP is accessible here. Assume
rapid dissociation and SMAD4 return during dephosphorylation. Removing
both phosphates per SMAD1 releases four Pi. Count two SMAD1 per
mixed trimer and one per export complex. BMP9 can reuse returned SMAD1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_acvr2a import smad1
from runs.contributions import l05_xpot as x
from runs.contributions.l07_smad import heterotrimer, smad4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SmadReset(Component):
    source = (
        "Pool sequential hydrolyses into one reset with buffered metal "
        "and water. Borrow SMAD complex loss scale of 0.5/T at 1 U "
        "phosphatase. Assume one Ran-GTP per export, XPOT hydrolysis "
        "scales, and rapid transit and carrier return."
    )
    phosphatase: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    nine: Stock = reads_amount(U)
    nine_bound: Stock = reads_amount(U)
    nine_free: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    editing = parameter(0.5 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    # Use the same provisional kinetics for both substrates. The SMAD9
    # pulse is already dephosphorylated, without assuming a phosphatase.
    bind_nine = cycle(rate=capture * nine * carrier * ran,
                      per_cycle=[move(1, nine, nine_bound), spend(1, carrier), spend(1, ran)])
    export_nine = cycle(rate=(basal + hydrolysis * gap) * nine_bound,
                        per_cycle=[move(1, nine_bound, nine_free), form(1, carrier),
                                   form(1, gdp), form(1, pi)], publish_extent=True)
    reset = cycle(rate=editing * phosphatase * trimer,
                  per_cycle=[move(1, trimer, partner), form(2, cargo), form(4, pi)], publish_extent=True)
    bind = cycle(rate=capture * cargo * carrier * ran,
                 per_cycle=[move(1, cargo, bound), spend(1, carrier), spend(1, ran)])
    export = cycle(rate=(basal + hydrolysis * gap) * bound,
                   per_cycle=[move(1, bound, returned), form(1, carrier), form(1, gdp), form(1, pi)],
                   publish_extent=True)


ppm1a, cargo, carrier, bound = (
    cell.stock(nucleus, name, U) for name in
    ("active_ppm1a", "nuclear_dephospho_smad1", "ranbp3l", "ranbp3l_smad1_ran_gtp")
)
nine = cell.stock(nucleus, "nuclear_dephospho_smad9", U)
nine_bound = cell.stock(nucleus, "ranbp3l_smad9_ran_gtp", U)
nine_free = cell.stock(cytosol, "unphosphorylated_smad9", U)
route = SmadReset(nine=nine, nine_bound=nine_bound, nine_free=nine_free,
                  phosphatase=ppm1a, trimer=heterotrimer, partner=smad4, cargo=cargo,
                  carrier=carrier, ran=x.ran_gtp, bound=bound, gap=x.gap, returned=smad1,
                  gdp=x.ran_gdp, pi=x.phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(ppm1a, 0.025 * U / T, source="Assume balanced supply at 0.25 U active enzyme."),
    degradation(ppm1a, 0.1 / T, source="Assume 10 T lifetime, slower than trimer exchange."),
)
# Conserved carrier pulse matching SMAD4 abundance.
start: dict[Stock, Quantity] = {
    ppm1a: 0.25 * U, cargo: 0 * U, carrier: 0.5 * U, bound: 0 * U,
    nine: 0 * U, nine_bound: 0 * U, nine_free: 0 * U,
}
