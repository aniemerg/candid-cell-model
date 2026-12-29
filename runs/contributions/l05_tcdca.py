"""Human-GEM MAR01720, Q14032 RHEA:49785 PMIDs 12810727 and
17256745. Use the peroxisomal BAAT sites and taurine exchange in
l05_taurocholate. Capture commits one taurine and one C24 ester.
Amidation frees the site and returns CoA locally. Supply cytosolic
TCDCA to BSEP via effective export without another ATP charge here.

At matched chenodeoxycholoyl-CoA vary taurine and compare glycine
conjugation, ACOT8 release and BSEP taurocholate export. Track one
C24 and one taurine across held, peroxisomal, cellular and exported
TCDCA, including sinusoidal input separately. Held also retains CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_taurocholate import active, cheno, choloyl, litho, local, coa, peroxisome
from runs.contributions.l08_oatp1b1 import tcdca
from runs.nuclear_inventory import cell


class TcdcaConjugation(Component):
    source = (
        "Match BAAT unit donor and taurine scales, common donor "
        "competition and 1/T commitment, transfer and export. No "
        "relative substrate preference or transport protein inferred."
    )
    active: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    cheno: Stock = reads_amount(U)
    choloyl: Stock = reads_amount(U)
    litho: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    capture = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    _fraction = cheno / (1 * U + cheno + choloyl + litho) * local / (1 * U + local)
    bind = cycle(rate=capture * active * _fraction,
                 per_cycle=[move(1, active, held), spend(1, local), spend(1, cheno)])
    transfer = cycle(rate=turnover * held,
                     per_cycle=[move(1, held, active), form(1, coa), form(1, bile)], publish_extent=True)
    export = flow(source=bile, target=outside, rate=delivery * bile, publish_total=True)


held = cell.stock(peroxisome, "baat_chenodeoxycholoyl_taurine", U)
bile = cell.stock(peroxisome, "taurochenodeoxycholate", U)
parts: tuple[Component, ...] = (
    TcdcaConjugation(active=active, local=local, cheno=cheno, choloyl=choloyl, litho=litho,
                     held=held, bile=bile, coa=coa, outside=tcdca),
)
start: dict[Stock, Quantity] = {held: 0 * U, bile: 0 * U}
