"""R-HSA-8943003 and R-HSA-8943040. PMIDs 17108083 and 18316726
support SHPRH and HLTF polyubiquitination. Each curated reaction
counts one donor in the initial complex plus eight more and releases
nine UBE2N:UBE2V2 pairs. Follow this bookkeeping convention without
asserting an observed uniform chain length. Compare continued
occupancy against the existing single extension and release branches.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_hltf as h, l09_shprh as s
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class RetainedClamp(Component):
    source = (
        "Assume competition with immediate release on a 1 T scale. "
        "Transfer the already bound donor and retain both ligase and "
        "RAD18:UBE2B. Use the same residence for either ligase."
    )
    initial: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    begin = cycle(rate=activity * initial,
                  per_cycle=[move(1, initial, retained), form(1, idle)])


class RepeatTransfer(Component):
    source = (
        "Resolve each additional K63 transfer at 1/T with unit "
        "charged donor as for the first. Count chain length per "
        "retained PCNA trimer at one K164 site."
    )
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(rate=transfer * substrate * charged,
                   per_cycle=[move(1, substrate, product), move(1, charged, idle)])


class ReleaseClamp(Component):
    source = "Assume 1 T final dissociation independent of remaining donor supply."
    retained: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    rate_constant = parameter(1 / T, nonnegative=True)
    release = cycle(rate=rate_constant * retained,
                    per_cycle=[spend(1, retained), form(1, product), form(1, partner), form(1, ligase)],
                    publish_extent=True)


product = cell.stock(nucleus, "pcna_k164_k63_10ub", U)
routes = (("hltf", h.hltf, h.bound), ("shprh", s.active, s.bound))
# Each stage holds one ligase, one RAD18 pair and n ubiquitins on PCNA.
held = {(name, n): cell.stock(nucleus, f"{name}_rad18_pcna_{n}ub", U)
        for name, _, _ in routes for n in range(2, 11)}
parts: tuple[Component, ...] = tuple(
    component for name, ligase, initial in routes for component in (
        Access(pool=initial).named(name + "_clamp_access"),
        RetainedClamp(initial=initial, retained=held[name, 2], idle=h.empty).named(name + "_retain"),
        *(RepeatTransfer(substrate=held[name, n], product=held[name, n + 1],
                         charged=h.charged, idle=h.empty).named(f"{name}_pcna_add_{n+1}")
          for n in range(2, 10)),
        ReleaseClamp(retained=held[name, 10], product=product, partner=h.partner,
                     ligase=ligase).named(name + "_release_pcna"),
    )
)
start: dict[Stock, Quantity] = {product: 0 * U, **{v: 0 * U for v in held.values()}}
