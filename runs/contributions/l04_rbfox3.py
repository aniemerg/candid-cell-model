"""PMID 21177649. Mouse CNS and cultured cell data support
PSF-dependent Fox-3 activation of MYH10 N30 inclusion. Borrow the
direction for a conditional human neuronal precursor. Assume a
reversible nuclear 1:1 complex precedes engagement, with PTK6
docking excluding SFPQ use in this complex. Compare matched SFPQ
pulses with varying RBFOX3 for SFPQ redistribution and N30 choice.
Count one of each factor in the pair and in committed precursor.
Resolve nuclear splice products only, with no motor activity assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_sfpq import free as sfpq
from runs.contributions.l04_srrm4 import NeuralChoice
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Myh10Choice(NeuralChoice):
    source = "Borrow 1 T paired-factor capture, inclusion and basal skipping from PTBP2."


fox, pair, pre, held, included, skipped = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "nuclear_rbfox3", "rbfox3_sfpq", "myh10_precursor", "myh10_rbfox3_sfpq",
        "myh10_n30_included", "myh10_n30_skipped",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=sfpq).named("sfpq_access"),
    Access(pool=pair).named("rbfox3_sfpq_access"),
    Access(pool=pre).named("myh10_choice_access"),
    # Match unit capture to processing and assume 2 T residence.
    CapPartner(cap=fox, partner=sfpq, occupied=pair, association=1 / (U * T)).named("rbfox3_sfpq_pair"),
    Myh10Choice(precursor=pre, factor=pair, bound=held, included=included, skipped=skipped),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
