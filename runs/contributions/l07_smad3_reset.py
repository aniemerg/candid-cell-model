"""P84022. PMID 16751101 supports nuclear PPM1A termination of
Smad2/3 signaling. PMIDs 19289081 and 21960005 support RanBP3
export. Use the available dephosphorylated carrier fraction already
assigned to SMAD2. Assume no additional carrier phosphorylation.

After a TGFBR1 pulse compare sustained SERPINE1 and SMAD7 RNA
output with and without reset. Both promoters protect their bound
trimers until dissociation. Reset of each released trimer returns
one SMAD4 and four Pi plus two exportable SMAD3. Each export takes
one shared carrier and one Ran-GTP, releasing GDP and another Pi.
Count carrier across free, SMAD2-bound and SMAD3-bound states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_ranbp3 as r, l05_xpot as x
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import plain, trimer
from runs.nuclear_inventory import cell, nucleus


class SmadThreeRecovery(Component):
    source = (
        "Borrow SMAD2 recovery 2 T reset at unit PPM1A. Lump four "
        "hydrolyses and rapid SMAD4 return. Use matching carrier "
        "capture, RanGAP hydrolysis and rapid carrier return."
    )
    phosphatase: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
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
    remove = cycle(rate=reset * complex_ * phosphatase,
                   per_cycle=[move(1, complex_, partner), form(2, cargo), form(4, pi)], publish_extent=True)
    capture = cycle(rate=binding * cargo * carrier * ran,
                    per_cycle=[move(1, cargo, bound), spend(1, carrier), spend(1, ran)])
    export = cycle(rate=(basal + hydrolysis * gap) * bound,
                   per_cycle=[move(1, bound, cytosolic), form(1, carrier), form(1, gdp), form(1, pi)],
                   publish_extent=True)


cargo = cell.stock(nucleus, "nuclear_dephospho_smad3", U)
bound = cell.stock(nucleus, "ranbp3_smad3_ran_gtp", U)
parts: tuple[Component, ...] = (
    SmadThreeRecovery(phosphatase=r.ppm1a, complex_=trimer, partner=r.smad4, cargo=cargo,
                      carrier=r.free, ran=x.ran_gtp, bound=bound, gap=x.gap, cytosolic=plain,
                      gdp=x.ran_gdp, pi=x.phosphate_c),
    RemodelerAccess(pool=r.free).named("ranbp3_smad_access"),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, bound: 0 * U}
