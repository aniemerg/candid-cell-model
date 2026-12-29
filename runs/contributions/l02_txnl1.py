"""O43396. Compare soluble TXNL1 use of cystine and GSSG.
Redox Biology PII S2213231723002987 reports human TXNRD1-dependent
reduction of both substrates in vitro. Test access in the cytosol,
without assigning the proteasome-associated fraction (PMID 19349277)
or assuming a dominant contribution relative to GSR.

Vary imported cystine at fixed GSSG and NADPH. Compare GCL input,
GSR demand and competing thioredoxin recovery. One NADPH restores
one active pair which can reduce one disulfide to two thiols.
Count two sulfur equivalents per cystine or GSSG, one per product.
Buffer protons. Reduced enzyme retirement removes a stored pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import ThioredoxinReduction, dimer, nadph, nadp
from runs.contributions.l06_cth import cysteine
from runs.contributions.l06_gsr import gsh, gssg
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rbat import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TxnlRecovery(ThioredoxinReduction):
    source = (
        "At least tenfold higher apparent Km than Trx1 in vitro. "
        "Assume equal turnover at saturation and one tenth Trx1 "
        "dilute efficiency as a sensitivity comparison."
    )


class TxnlReduction(Component):
    source = "Assume matching 1 T unit encounters to isolate competition, without inferring selectivity."
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U*T), nonnegative=True)
    reduce = cycle(rate=activity * donor * substrate,
                   per_cycle=[move(1, donor, spent), spend(1, substrate), form(2, product)],
                   publish_extent=True)


ox = cell.stock(cytosol, "soluble_txnl1_oxidized", U)
red = cell.stock(cytosol, "soluble_txnl1_reduced", U)
parts: tuple[Component, ...] = (
    TxnlRecovery(enzyme=dimer, oxidized=ox, reduced=red, nadph=nadph, nadp=nadp,
                 activity=0.1 / (U*U*T)),
    TxnlReduction(donor=red, spent=ox, substrate=inside, product=cysteine).named("txnl1_cystine"),
    TxnlReduction(donor=red, spent=ox, substrate=gssg, product=gsh).named("txnl1_gssg"),
    Access(pool=ox).named("txnl1_ox_access"),
    Access(pool=red).named("txnl1_red_access"),
    synthesis(ox, 0 * U/T, source="Optional soluble TXNL1 delivery."),
    *(degradation(s, 0.1/T, source="Borrow free TXNRD1 lifetime.") for s in (ox, red)),
)
start: dict[Stock, Quantity] = {ox: 0 * U, red: 0 * U}
