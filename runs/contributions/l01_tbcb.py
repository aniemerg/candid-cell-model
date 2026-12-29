"""Can a TBCB-held alpha chain finish a waiting beta-containing complex?

Compare matched alpha input with and without TBCB when beta is already
held on D. Count one alpha and GTP per occupied B, one beta and GTP per
occupied D. Pairing hydrolyzes the beta nucleotide and sends the GDP
dimer to existing exchange. Free plus loaded B is fixed on this interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_tbcd import waiting, resting, tbcc
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tubulin_cct import alpha, sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaHandoff(Component):
    source = (
        "R-HSA-389972 and PMC2138046 support alpha-tubulin capture by B "
        "and productive folding with partner cofactors. Assume one chain "
        "per B, weak reversible escape and rapid transfer to the E site "
        "of a D-loaded set followed by C action. Share l01_tbcd's "
        "dilute TBCC coefficient of 1/(U^2 T). Borrow 1 T encounters "
        "at unit partners from TBCA and assume a 4 T escape time. Share "
        "loaded B and D at up to two nominal encounters per T."
    )
    chain: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    catalyst: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    completion = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    alpha_access = share(held, capacity=ceiling * held, grant=proportional)
    beta_access = share(partner, capacity=ceiling * partner, grant=proportional)
    bind = cycle(rate=capture * chain * carrier,
                 per_cycle=[spend(1, chain), spend(1, carrier), form(1, held)])
    escape = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, carrier), form(1, chain)])
    pair = cycle(
        rate=completion * catalyst * held * partner,
        per_cycle=[spend(1, held), spend(1, partner), form(1, carrier),
                   form(1, available), form(1, dimer), form(1, pi)], publish_extent=True,
    )


tbcb = cell.stock(cytosol, "free_tbcb", U)
held = cell.stock(cytosol, "tbcb_alpha_tubulin_gtp", U)
route = AlphaHandoff(chain=alpha.intermediate, carrier=tbcb, held=held, partner=waiting,
                     catalyst=tbcc, available=sites, dimer=resting, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {tbcb: 0 * U, held: 0 * U}
