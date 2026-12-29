"""R-HSA-9021523. WWP2 tags new NOTCH3 and gives it a fate.

PMID 25356737 (2014, abstract read, ovarian carcinoma cells and a mouse
xenograft): WWP2 and Notch3 levels run inversely in ovarian carcinomas,
ectopic WWP2 reduces tumour growth and suppresses the Notch3-driven
phenotypes, and the authors read WWP2 as a negative regulator of Notch3
signalling. Reactome records the reaction as WWP2 ubiquitinating NOTCH3.

l05_notch3 builds the receptor from the NICD1-RBPJ-MAML1 response: the
promoter makes a message, the shared ribosomes translate it and the product
notch3_protein had no consumer at all, so it only accumulated. This gives
it the one the event names.

An optional cytosolic WWP2 cohort docks one NOTCH3, spends one charged
ubiquitin package from the shared pool of l09_fem1a, and releases a tagged
receptor that takes a free proteasome slot of l09_turnover and leaves as
peptide equivalents. WWP2 is released at transfer and the slot at
processing, as in the FEM1A and MID2 routes this follows.

What competes and what sees it. Not the receptor, which has no other use
yet: this cell stops at the translated protein and has no surface delivery
or trans contact for NOTCH3, so the pool's only fate is this one, and that
is stated rather than hidden. What competes is upstream and downstream: the
packages are shared with every cytosolic ligase here, so a NOTCH3 load
slows FEM1A, MID2, STUB1 and the DLL4 marking of l09_mib1_dll4, and the
slots are shared with every proteasome client, so ERAD and the APC/C
cargoes wait longer. Through its own promoter the route also closes a loop:
less NOTCH3 protein for the same NICD1 input.

Not resolved: whether WWP2 acts on the full-length receptor, on NICD3, or
on both; the HECT transfer mechanism, which is pooled into one package; any
chain linkage; and whether the ovarian-cancer setting of the paper carries
to a normal cell, which is why the ligase is an optional cohort and not a
standing pool.

WWP2 starts at zero and the NOTCH3 promoter needs a NICD1 pulse, so the
default cell is unchanged. Supply both and compare NOTCH3 protein, free
packages and free slots with the ligase on and off. Count a docked complex
as one receptor and one ligase. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_turnover as p
from runs.contributions.l05_notch3 import protein
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WwpNotchThree(Recognition):
    source = (
        "R-HSA-9021523 and PMID 25356737 for the ligase and the direction; "
        "the paper reports levels and phenotypes, no rate. Reuse the "
        "l09_fem1a recognition scheme as the other adaptors here do: 1 T "
        "docking at unit ligase, 2 T escape returning both partners, and "
        "one precharged package per receptor at 1/(U T), with chain length "
        "pooled. The ligase is held while docked and released at transfer."
    )


active, held, tagged, busy, products = states = tuple(cell.stock(cytosol, key, U) for key in (
    "active_wwp2", "wwp2_notch3", "tagged_notch3", "proteasome_notch3",
    "notch3_peptide_equivalents",
))
# NOTCH3 protein keeps its declaration and translation in l05_notch3, the
# packages theirs in l09_fem1a and the slots theirs in l09_turnover.
parts: tuple[Component, ...] = (
    WwpNotchThree(free=active, client=protein, complexed=held, donor=donor,
                  tagged=tagged).named("l09_wwp2_notch3"),
    Delivery(extracted=tagged, available=p.free, occupied=busy).named("l09_deliver_notch3"),
    p.Process(bound=busy, free=p.free, products=products).named("l09_process_notch3"),
    p.Access(pool=held).named("l09_wwp2_notch3_access"),
    p.Access(pool=active).named("l09_active_wwp2_access"),
    synthesis(active, 0 * U / T, source="Optional cytosolic WWP2 cohort."),
    degradation(active, 0.1 / T, source="Borrow the 10 T free-ligase lifetime of l09_fem1a."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
