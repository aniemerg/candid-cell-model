"""Q9H6Z4 PMID 19289081. RANBP3 recognizes dephosphorylated SMAD2
and mediates Ran-dependent export. Use nuclear PPM1A (PMID 16751101)
on free reporter-competent SMAD2:SMAD4. This competes with intact
pair export. Leave promoter-bound material inaccessible until release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_xpot as x
from runs.contributions.l07_rbpms import imported
from runs.contributions.l08_ranbp3l import ppm1a
from runs.contributions.l10_tgfbr1 import smad2, smad4
from runs.nuclear_inventory import cell, nucleus


class SmadTwoRecovery(Component):
    source = (
        "Use l07_rbpms 1:1 reporter unit. Pool sequential hydrolyses "
        "and rapid SMAD4 return. Borrow RANBP3L 2 T reset at unit "
        "PPM1A, unit capture, one Ran-GTP per export and XPOT hydrolysis "
        "scales. Assume rapid return of carrier without CRM1."
    )
    phosphatase: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reset = parameter(0.5 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=reset * pair * phosphatase,
                   per_cycle=[move(1, pair, cargo), form(1, partner), form(2, pi)], publish_extent=True)
    capture = cycle(rate=binding * cargo * carrier * ran,
                    per_cycle=[move(1, cargo, bound), spend(1, carrier), spend(1, ran)])
    export = cycle(rate=(basal + hydrolysis * gap) * bound,
                   per_cycle=[move(1, bound, cytosolic), form(1, carrier), form(1, gdp), form(1, pi)],
                   publish_extent=True)


free, cargo, bound = (
    cell.stock(nucleus, name, U) for name in (
        "free_ranbp3", "nuclear_dephospho_smad2", "ranbp3_smad2_ran_gtp",
    )
)
parts: tuple[Component, ...] = (
    SmadTwoRecovery(phosphatase=ppm1a, pair=imported, partner=smad4, cargo=cargo, carrier=free,
                    ran=x.ran_gtp, bound=bound, gap=x.gap, cytosolic=smad2, gdp=x.ran_gdp, pi=x.phosphate_c),
)
# Compare reporter occupancy and receptor reuse with fixed RBPMS.
# Bound retains one SMAD2 and Ran. Free plus bound carrier is constant.
start: dict[Stock, Quantity] = {free: 0.5 * U, cargo: 0 * U, bound: 0 * U}
