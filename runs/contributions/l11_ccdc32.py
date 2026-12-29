"""Membrane-assisted AP2 completion competes with soluble completion.

Vary PI(4,5)P2 at fixed AAGAB and CCDC32. Compare attached tetramers
and TFRC entry. Both recruited intermediates hold CCDC32, alpha, sigma
and one PIP2. Completion transfers the lipid into the shared AP2 seed
pool and releases CCDC32. No second lipid capture is required.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_ap2a1 as one, l11_ap2a2 as two
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap2_seed import pip2, attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdaptinPair(SkaPairing):
    source = (
        "Q9BV29 PMC13267310 reconstituted AP2 assembly. Resolve a "
        "beta2/mu2 pair and PI(4,5)P2 recruitment of CCDC32-bound "
        "alpha/sigma. Assume AP2 seed 1/(U T) encounter and 0.5/T "
        "escape. Use both alpha paralogs without preference."
    )


class MembraneCompletion(Component):
    source = (
        "PMC13267310 membrane relief of CCDC32 inhibition. Assume "
        "beta2/mu2 joins localized half adaptor with 1 T unit encounter "
        "and direct lipid handover. Keep the original soluble route "
        "for sequential unpaired mu2 and beta2 capture."
    )
    localized: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=rate * localized * pair,
                   per_cycle=[move(1, localized, assembled), spend(1, pair), form(1, released)],
                   publish_extent=True)


pair, first, second = states = tuple(cell.stock(cytosol, name, U) for name in (
    "ap2_beta2_mu2", "pip2_ccdc32_ap2a1_sigma", "pip2_ccdc32_ap2a2_sigma"))
parts: tuple[Component, ...] = (
    AdaptinPair(first=two.beta, second=two.mu, pair=pair).named("ap2_beta_mu_pair"),
    Access(pool=pair).named("ap2_beta_mu_access"),
    *(part for alpha, local, name in ((one.handed, first, "a1"), (two.handed, second, "a2"))
      for part in (
          Access(pool=alpha).named("ccdc32_cytosol_" + name),
          Access(pool=local).named("ccdc32_membrane_" + name),
          AdaptinPair(first=alpha, second=pip2, pair=local).named("ccdc32_dock_" + name),
          MembraneCompletion(localized=local, pair=pair, assembled=attached,
                             released=two.ccdc32).named("ccdc32_complete_" + name),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
