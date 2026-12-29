"""R-HSA-2426530. Hopf et al. 2001 and Kvansakul et al. 2001
support a perlecan domain IV IG3 contact with the nidogen G2
domain while nidogen retains laminin. Select gamma1 trimers and
one HSPG2 per occupied linker. Extend the NID1 geometry to NID2
as an assumption. Keep direct HS contacts in l05_perlecan_ln
separate and ignore multiple concurrent contacts on the same core.

At fixed deposited HSPG2, compare laminin-111 engagement by beta1
and collagen IV bridging through NID2 across NID1 input. Count
each retained trimer with one nidogen and one intact perlecan.
Release the core before any linker dissociation or processing.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_alpha6_laminin import ln211, ln221, ln511, ln521
from runs.contributions.l05_nid2_laminin import states as nid2, labels
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin111 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreBridge(MatrixContact):
    source = "Borrow matrix 1/(U T) encounter and 10 T residence. Assume similar exposed G2 across trimers."


nid1 = (site, ln211, ln221, ln511, ln521)
contacts = tuple(
    (f"nid{i}_ln{name}", pool, cell.stock(cytosol, f"perlecan_nid{i}_ln{name}", U))
    for i, cohort in enumerate((nid1, nid2), 1) for name, pool in zip(labels, cohort)
)
parts: tuple[Component, ...] = (
    *(CoreBridge(receptor=perlecan, matrix=pool, bound=held, release=0.1 / T).named("hspg2_" + name)
      for name, pool, held in contacts),
    *(Access(pool=pool).named("nid2_ln" + name + "_access") for name, pool in zip(labels[1:], nid2[1:])),
)
start: dict[Stock, Quantity] = {held: 0 * U for _, _, held in contacts}
