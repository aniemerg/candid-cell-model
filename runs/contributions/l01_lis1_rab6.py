"""R-HSA-8849350. Compare PAF hydrolysis and retrograde arrival with
equal supplied LIS1 dimers and variable Rab6A-GDP. Poised retains one
motor, dynactin and LIS1 dimer. The existing transport step returns one
complete dynein-dynactin-BICD2 set, with LIS1 released before motion.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l06_pafah import beta_pair
from runs.contributions.l11_dynactin import dynein, dynactin, bicd2
from runs.contributions.l11_ric1 import mobile, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LisExchange(Component):
    source = (
        "PMID 32341547 and doi:10.1038/s41556-020-0506-z support LIS1 "
        "promotion of motor assembly. Approximate one effective motor "
        "as in l11_dynactin, with permissive tracks. Lump Rab6A carrier "
        "capture of BICD2 and replacement of LIS1. Borrow BICD2 ternary "
        "assembly and release scales, RIC1 engagement at unit adaptor "
        "and shared 2/T ceilings. Use the exchangeable l06_pafah pulse."
    )
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    lis: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    recruitment = parameter(0.5 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    lis_access = share(lis, capacity=ceiling * lis, grant=proportional)
    adaptor_access = share(adaptor, capacity=ceiling * adaptor, grant=proportional)
    poised_access = share(poised, capacity=ceiling * poised, grant=proportional)
    recruit = cycle(rate=recruitment * motor * scaffold * lis,
                    per_cycle=[spend(1, motor), spend(1, scaffold), spend(1, lis), form(1, poised)])
    abort = cycle(rate=release * poised,
                  per_cycle=[spend(1, poised), form(1, motor), form(1, scaffold), form(1, lis)])
    displace = cycle(rate=loading * poised * adaptor * carrier,
                     per_cycle=[spend(1, poised), spend(1, adaptor),
                                move(1, carrier, engaged), form(1, lis)], publish_extent=True)


poised = cell.stock(cytosol, "dynein_dynactin_lis1", U)
parts: tuple[Component, ...] = (
    LisExchange(motor=dynein, scaffold=dynactin, lis=beta_pair, poised=poised,
                adaptor=bicd2, carrier=mobile, engaged=loaded),
)
start: dict[Stock, Quantity] = {poised: 0 * U}
