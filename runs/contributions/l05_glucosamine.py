"""Human-GEM MAR04495. P19367 and PMID 1637300 support D-glucosamine
phosphorylation by human HK1. MeSH D006593 lists ITP as an alternative
hexokinase donor. Treat this particular donor-acceptor pairing as
model-based. Use a trace cytosolic glucosamine pulse and minor ITP
so inhibition of bulk glucose trapping by these substrates is omitted.

Vary ITPA at matched sugar and compare NUDT16 hydrolysis and GNPDA1
return to F6P. Every amino sugar retains its nitrogen and gains one
phosphate with one corresponding IDP or ADP. Buffer Mg and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_amdhd2 import glcn6
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_agl import hk1, glucose, fructose, g6p, f6p, phosphate_c
from runs.contributions.l10_ndpk_idp import itp, idp, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlucosamineTrapping(Component):
    source = (
        "Borrow HK1 feedback and glucose/fructose scales in l10_agl. "
        "Assume glucosamine midpoint 1 U and equal 0.2/T turnover. "
        "Use a tenfold weaker alternative donor weight as a sensitivity "
        "assumption, with zero removing the ITP route."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    g6p: Stock = reads_amount(U)
    f6p: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    itp: Stock = reads_amount(U)
    idp: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    weight = parameter(0.1, nonnegative=True)
    _sugars = 1 + glucose / (0.1 * U) + fructose / (5 * U) + sugar / (1 * U)
    _feedback = (g6p + (10.8 / 160) * f6p) * (1 * U + 0.5 * pi) / (1 * U + pi)
    _capacity = turnover * enzyme * sugar / (1 * U) / _sugars / (1 * U + atp + weight * itp + _feedback)
    usual = cycle(rate=_capacity * atp,
                  per_cycle=[move(1, sugar, product), move(1, atp, adp)], publish_extent=True)
    alternative = cycle(rate=_capacity * weight * itp,
                        per_cycle=[move(1, sugar, product), move(1, itp, idp)], publish_extent=True)


sugar = cell.stock(cytosol, "glucosamine", U)
parts: tuple[Component, ...] = (
    Access(pool=sugar).named("free_glucosamine_access"),
    GlucosamineTrapping(enzyme=hk1, sugar=sugar, product=glcn6, glucose=glucose,
                        fructose=fructose, g6p=g6p, f6p=f6p, pi=phosphate_c,
                        atp=atp_c, adp=adp_c, itp=itp, idp=idp),
)
start: dict[Stock, Quantity] = {sugar: 0 * U}
