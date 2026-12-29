"""Vary optional KMO at matched AFMID supply. Follow direct kynurenate
versus xanthurenate, accounting for other kynurenine exits. Each
hydroxylation consumes NADPH and oxygen. Each amine transfer supplies
one glutamate even before ring closure. No matrix 3-HK exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_afmid import kyn, kyat1, keto, glutamate
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HydroxykynurenineRoute(Component):
    source = (
        "UniProt O15229 PMID 23575632, human KMO. Assume cytosolic "
        "access at outer mitochondrial membrane and FAD-loaded sites. "
        "Use coupled oxidation with buffered water and H+, 1/T and "
        "1 U substrate midpoints as unit-scale placeholders. Human-GEM "
        "MAR04244 RHEA:65889, choose Q16773 PLP-loaded KYAT1 with "
        "l02_afmid dilute coefficient. Assume spontaneous cyclization "
        "is fast relative to transfer at unit pools."
    )
    monooxygenase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    transaminase: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    open_chain: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    oxidation = parameter(1/T, nonnegative=True)
    transfer = parameter(0.5/(U*U*T), nonnegative=True)
    closure = parameter(2/T, nonnegative=True)
    hydroxylate = cycle(rate=oxidation * monooxygenase * substrate / (1*U + substrate)
                        * reduced / (1*U + reduced) * gas / (1*U + gas),
                        per_cycle=[move(1, substrate, hydroxy), move(1, reduced, oxidized),
                                   spend(1, gas)], publish_extent=True)
    exchange = cycle(rate=transfer * transaminase * hydroxy * acceptor,
                     per_cycle=[move(1, hydroxy, open_chain), move(1, acceptor, amino)],
                     publish_extent=True)
    cyclize = cycle(rate=closure * open_chain, per_cycle=[move(1, open_chain, ring)])


active, hydroxy, intermediate, ring = (cell.stock(cytosol, name, U) for name in (
    "active_kmo", "3_hydroxykynurenine", "4_aminohydroxyphenyl_2_4_dioxobutanoate", "xanthurenate",
))
parts: tuple[Component, ...] = (
    HydroxykynurenineRoute(monooxygenase=active, substrate=kyn, reduced=nadph, oxidized=nadp,
                            gas=oxygen, hydroxy=hydroxy, transaminase=kyat1, acceptor=keto,
                            amino=glutamate, open_chain=intermediate, ring=ring),
    synthesis(active, 0 * U/T, source="Optional KMO insertion and FAD loading."),
    degradation(active, 0.05/T, source="Borrow KYAT1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, hydroxy, intermediate, ring)}
