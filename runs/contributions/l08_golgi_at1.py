"""MAR08225, conditional Golgi AT-1 and the luminal arm of CASD1.

At fixed SLC35A1 delivery compare ST6GALNAC2 access with and without
a free Golgi CoA seed. Track each acetyl through donor, charged
enzyme and modified sugar. CoA stays balanced separately on each
side. Count one CMP in either sugar. No free CMP released here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc33a1 import donor, coa
from runs.contributions.l06_st6galnac2 import golgi_stock, donor as sugar
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class LuminalAcetylation(Component):
    source = (
        "doi:10.1038/s41467-026-71333-y Golgi SLC33A1 supplies CASD1. "
        "doi:10.1038/ncomms8673 purified luminal domain and CMP-Neu5Ac "
        "via acetyl-enzyme. Pool mono-O-acetyl positions and omit "
        "the independent transmembrane arm. Borrow ER CoA antiport "
        "and 1/T unit-input turnover for each dilute step."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=exchange * carrier * cyt * inside,
                  per_cycle=[move(1, cyt, local), move(1, inside, outside)], publish_extent=True)
    leave = cycle(rate=exchange * carrier * local * outside,
                  per_cycle=[move(1, local, cyt), move(1, outside, inside)], publish_extent=True)
    load = cycle(rate=transfer * enzyme * local,
                 per_cycle=[move(1, enzyme, charged), move(1, local, inside)], publish_extent=True)
    modify = cycle(rate=transfer * charged * acceptor,
                   per_cycle=[move(1, charged, enzyme), move(1, acceptor, product)], publish_extent=True)


carrier, local, free, enzyme, charged, product = (
    golgi_stock(name) for name in ("slc33a1", "acetyl_coa", "coa", "casd1", "acetyl_casd1", "cmp_o_acetyl_neu5ac")
)
parts: tuple[Component, ...] = (
    LuminalAcetylation(carrier=carrier, cyt=donor, local=local, outside=coa, inside=free,
                       enzyme=enzyme, charged=charged, acceptor=sugar, product=product),
    Access(pool=local).named("golgi_acetyl_coa_access"),
    Access(pool=enzyme).named("free_casd1_access"),
    synthesis(enzyme, 0 * U / T, source="Optional CASD1 cohort, charged enzyme protected."),
    degradation(enzyme, 0.1 / T, source="Assume ER ATase lifetime 10 T."),
    degradation(carrier, 0.1 / T, source="Prelocalized Golgi fraction only. ER owns synthesis."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, local, free, enzyme, charged, product)}
