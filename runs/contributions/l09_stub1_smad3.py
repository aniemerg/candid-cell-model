"""STUB1 (CHIP) tags resting cytosolic SMAD3 before TGFBR1 can mark it.

Reactome R-HSA-2187368 (release 99, Reaction, cytosol): SMAD3:STUB1
+ Ub -> Ub-SMAD3 + STUB1, with the complex itself as the ligase. Its
preceding contact R-HSA-2187375 is included as a reversible one-to-one
binding. PMID 14701756 and PMID 15781469 (cultured cell lines, CHIP
overexpression and knockdown) report that CHIP binds SMAD3 with or
without TGF-beta, ubiquitinates it, and that CHIP abundance inversely
sets the basal Smad3 level and the sensitivity to TGF-beta. Neither
gives a rate constant, so all coefficients are assumed.

Select unphosphorylated SMAD3 in cytosol, the form the event uses.
Reuse active STUB1 from l02_dnaja2, where it also serves CFTR triage,
POLB and AQP2 clients, and the precharged packages it draws there.
STUB1 is an optional input that starts empty, so the route is silent
by default. Tagged SMAD3 is held for the following event
(R-HSA-2187382, proteasomal loss) and is not marked by the receptor.

Compare, at an equal receptor pulse, the first SMAD3 mark in
l07_smad7_pai and SERPINE1 occupancy as STUB1 varies, and the STUB1
left for its other clients as SMAD3 varies. Implemented without
execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dnaja2 import ligase
from runs.contributions.l07_smad7_pai import plain
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChipSmadThree(Recognition):
    source = (
        "R-HSA-2187375 and R-HSA-2187368, PMID 15781469. Assumed, "
        "replaceable values borrowed from the l09_fem1a recognition "
        "scheme: 1 T docking at unit STUB1, 2 T escape that returns "
        "both partners intact, and transfer at 1/(U T) of one "
        "precharged package per SMAD3 with chain length pooled. "
        "STUB1 is held from docking and released at transfer. "
        "Chaperone dependence of the contact is not resolved and "
        "is absorbed in the docking coefficient."
    )


held, tagged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "stub1_smad3", "stub1_tagged_smad3",
))
parts: tuple[Component, ...] = (
    ChipSmadThree(free=ligase, client=plain, complexed=held, donor=donor,
                  tagged=tagged).named("l09b_stub1_smad3"),
    Access(pool=held).named("l09b_stub1_smad3_access"),
    # Tagged SMAD3 is now drawn by both fates in l09b_smad3_proteasome
    # (proteasomal loss and chain removal), so its one shared policy belongs
    # here with the declaration.
    Access(pool=tagged).named("l09b_stub1_tagged_smad3_access"),
)
# Held counts one SMAD3 and one STUB1, protected from free STUB1 loss.
# Tagged counts one SMAD3 and one package. Free SMAD3, STUB1 and
# packages keep the single policies published with or for them.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
