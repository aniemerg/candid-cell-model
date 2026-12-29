"""R-HSA-380294, PMID 24695856. C-Nap1 leaves mature CEP135.

Represent collective phosphorylation with the smallest multisite case,
two independent NEK2 encounters. Start with an optional cohort tethered
at mature proximal ends. These are contact sites on existing walls,
separate from soluble CEP135 sets for constructing new daughters.
Compare LRRC45 release at matched active NEK2 with varying tether load.
Count both docked states toward NEK2. Every unreleased state contains
one contact and one C-Nap1. The primed pair carries one phosphate and
released C-Nap1 carries two. Leave reset outside mitotic entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lrrc45 import nek2, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class AnchorRelease(Component):
    source = (
        "Borrow l12_lrrc45 encounter, residence (2 T) and transfer "
        "at unit ATP (1/T) for both marks. Assume distributive action, "
        "no phosphatase, two illustrative marks sufficient for release."
    )
    kinase: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    mark = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=bind * tether * kinase, per_cycle=[move(1, tether, first), spend(1, kinase)])
    escape = cycle(rate=off * first, per_cycle=[move(1, first, tether), form(1, kinase)])
    prime = cycle(rate=mark * first * atp,
                  per_cycle=[move(1, first, primed), form(1, kinase), move(1, atp, adp)])
    redock = cycle(rate=bind * primed * kinase, per_cycle=[move(1, primed, second), spend(1, kinase)])
    abort = cycle(rate=off * second, per_cycle=[move(1, second, primed), form(1, kinase)])
    remove = cycle(rate=mark * second * atp, publish_extent=True,
                   per_cycle=[move(1, second, released), form(1, kinase), form(1, exposed),
                              move(1, atp, adp)])


tether, first, primed, second, exposed, released = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "mature_cep135_cep250", "nek2_tethered_cep250", "tethered_p_cep250",
        "nek2_tethered_p_cep250", "unmasked_mature_cep135", "released_pp_cep250",
    )
)
parts: tuple[Component, ...] = (
    AnchorRelease(kinase=nek2, tether=tether, first=first, primed=primed, second=second,
                  exposed=exposed, released=released, atp=atp_c, adp=adp_c).named("cep250_anchorrelease"),
    # l02_cep135_cep250 docks soluble C-NAP1 on an unmasked platform,
    # so supply contacts here instead of a preloaded anchor cohort.
    synthesis(exposed, 0 * U / T, source="Conditional mature CEP135 contact cohort. Assumed."),
    # The unmasked contact gained a second consumer: l02b_pcm1_cep250
    # hands satellite-borne C-NAP1 to the same platform (PMID 15659651),
    # so it gets the one ceiling of its owner here.
    Access(pool=exposed).named("l01_unmasked_cep135_access"),
    Access(pool=first).named("nek2_cep250_access"),
    Access(pool=second).named("nek2_p_cep250_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
