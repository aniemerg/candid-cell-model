"""PMID 34404733, PATJ-associated WWP1 recruitment and AMOTL2
monoubiquitination in confluent cells. Compare YAP1 retention
and Par3 capture as CRB3A:PALS1:PATJ varies. Each intermediate
holds one apical complex and p100. All except docked also hold
one WWP1. One donor equivalent per loaded, tagged, released or
LATS-associated unit. LATS-MOB1 carries its existing MOB1 mark.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_amotl2 import adapter
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_crb3 import ternary
from runs.contributions.l06_map4k3 import paired, primed, kinase, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_wwp1 import active, donor, HectTransfer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalContact(SkaPairing):
    source = (
        "Assume p100 docks first, increasing WWP1 access. Borrow "
        "Crumbs 1/(U T) encounters and 2 T dwell for each partner "
        "and downstream LATS capture. No direct PATJ-HECT contact "
        "required. Select one sufficient ubiquitin, no chain growth."
    )


class UbAssistedPriming(Component):
    source = (
        "PMC4718409 supports LATS UBA-dependent activation. Assume "
        "transfer to LATS1:MOB1 with MAP4K3 as available priming "
        "kinase. Assume doubled access over l06_map4k3 while bound, "
        "then release for standard autophosphorylation. Borrow 1 T "
        "WWP1 departure and stop before deubiquitination."
    )
    tagged: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(2 / (U * U * T), nonnegative=True)
    leave = cycle(rate=off * tagged, per_cycle=[move(1, tagged, product), form(1, ligase), form(1, patch)])
    prime = cycle(rate=transfer * complex_ * kinase * atp, publish_extent=True,
                  per_cycle=[move(1, complex_, primed), form(1, product), move(1, atp, adp)])


docked, held, loaded, tagged, product, joint = states = tuple(
    cell.stock(cytosol, "amotl2_" + name, U)
    for name in ("patj", "patj_wwp1", "patj_wwp1_thioester", "patj_wwp1_ub", "monoub", "monoub_lats_mob")
)
parts: tuple[Component, ...] = (
    *(Access(pool=s).named("amotl2_" + label + "_access")
      for s, label in ((adapter, "free"), (docked, "patj"), (held, "wwp1"), (joint, "lats"))),
    ApicalContact(first=adapter, second=ternary, pair=docked).named("amotl2_crumbs"),
    ApicalContact(first=docked, second=active, pair=held).named("amotl2_wwp1"),
    HectTransfer(substrate=held, donor=donor, intermediate=loaded, product=tagged).named("amotl2_transfer"),
    ApicalContact(first=product, second=paired, pair=joint).named("amotl2_lats"),
    UbAssistedPriming(tagged=tagged, ligase=active, patch=ternary, product=product, complex_=joint,
                      kinase=kinase, primed=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
