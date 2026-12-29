"""Q5TZA2, PMID 16203858. Rootletin filaments associate with
C-Nap1 and undergo NEK2 phosphorylation at mitotic entry. Model
one proximal rootletin contact per unmarked CEP250 anchor and
assume that contact must clear before CEP250 priming.

At fixed active NEK2 compare mature CEP135 exposure and LRRC45
release across rootletin inputs. Both joint states retain CEP135,
CEP250 and one CROCC. The ternary retains one NEK2 and each
released rootletin carries one effective transferred phosphate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ccdc102b import JointLinkerRelease
from runs.contributions.l01_cep250 import tether, nek2, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RootletinRelease(JointLinkerRelease):
    source = (
        "Borrow CCDC102B association and transfer 1/(U T) and "
        "release 0.5/T. Assume marked CROCC cannot rebind over "
        "the disassembly pulse. No filament length inferred."
    )


free, joint, bound, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "proximal_crocc", "crocc_cep250_cep135", "nek2_crocc_anchor", "released_phospho_crocc",
))
parts: tuple[Component, ...] = (
    Access(pool=tether).named("mature_cep250_access"),
    Access(pool=joint).named("crocc_anchor_access"),
    Access(pool=bound).named("nek2_crocc_access"),
    RootletinRelease(first=free, second=tether, joint=joint, kinase=nek2,
                     bound=bound, released=released, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
