"""Differentiating multiciliated cell only. PMID 24934224 supports
Multicilin with E2F4 or E2F5 and DP1 driving centriole biogenesis
genes in Xenopus. doi:10.1038/ncomms15857 supports E2F4-dependent
Deup1 expression in mouse airway cells. Transfer to the human E2F4
branch. Use a preassembled E2F4-DP1 pulse distinct from E2F3-DP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_ccdc78 import sites
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Multicilin(Component):
    source = (
        "Assume one MCIDAS per free E2F4-DP1 and stable partners "
        "over a short induction interval. Borrow promoter binding and "
        "release times. With cytoplasmic organizing factors permissive, "
        "take one translated DEUP1 equivalent to supply one effective "
        "growth site after 1 T. This is a capacity conversion, no "
        "molecular count per deuterosome is known here."
    )
    factor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(assembled, capacity=limit * assembled, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    join = cycle(rate=encounter * factor * pair,
                 per_cycle=[move(1, pair, assembled), spend(1, factor)])
    split = cycle(rate=release * assembled, per_cycle=[move(1, assembled, pair), form(1, factor)])
    organize = flow(source=product, target=available, rate=maturation * product, publish_total=True)


class DeupBinding(PromoterBinding):
    source = "Assume one ternary complex per permissive DEUP1 promoter and AFP-like accessibility."


class DeupOutput(MNTTemplate):
    source = "Use 0.001 U background Pol II weight as in l07_rbpms. Lump processing and export."


factor, pair, assembled, vacant, occupied = (
    cell.stock(nucleus, name, U) for name in (
        "mcidas", "e2f4_dp1", "mcidas_e2f4_dp1", "deup1_promoter", "deup1_promoter_mcidas",
    )
)
message, inactive, engaged, product = (
    cell.stock(cytosol, name, U) for name in (
        "deup1_mrna", "inactive_deup1_mrna", "deup1_ribosomes", "available_deup1",
    )
)
parts: tuple[Component, ...] = (
    Multicilin(factor=factor, pair=pair, assembled=assembled, product=product, available=sites),
    DeupBinding(free=assembled, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed),
    DeupOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("deup1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("deup1"),
)
# Compare CCDC78 capture across MCIDAS inputs. Count assembled and
# occupied in both cofactor totals and track consumed site equivalents
# through the existing localized, growing and completed cohorts.
start: dict[Stock, Quantity] = {
    factor: 0 * U, pair: 0 * U, assembled: 0 * U, vacant: 0.001 * U, occupied: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U, product: 0 * U,
}
