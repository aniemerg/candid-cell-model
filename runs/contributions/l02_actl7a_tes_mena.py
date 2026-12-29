"""UPB-Q8N8S7-Q9Y615. Arp7A binds the Tes LIM2-3 domains, holding a
Tes:Mena pair in a ternary complex.

PMID 21278383 (Boeda et al. 2011, J Biol Chem; crystal structure and
cell work): Arp7A (ACTL7A), an orphan actin-related protein, forms a
complex with Tes and Mena in the subacrosomal layer of round
spermatids. Its N-terminal 65-residue extension binds Tes directly,
and the structure of the 1-65(Arp7A)-LIM2-3(Tes)-EVH1(Mena) complex
shows Arp7A residues 28-49 contacting the Tes LIM2-3 domains, with
two alanines in apolar pockets and a GPAK linker at the LIM2-3
junction.

So the direct binding is Arp7A to Tes, while Mena is in the same
complex through its own Tes contact: shared membership, not a
reported Arp7A-Mena interface. Coded accordingly: one Arp7A binds
the existing tes_mena state of l12_tes, which that module builds from
one accessible testin and one Mena EVH1 unit. A ternary complex
therefore holds all three, so Arp7A supply withdraws both Tes and
Mena from release back to their free pools, and less Mena is left for
the vinculin tether there, for lamellipodin in l01_enah, for RIAM in
l02_riam_enah and for surface ROBO4 in l02_robo4_enah. The tes_mena
pool had one exit and now has two, so a policy is added with its
owner.

Assumed: one Arp7A per pair and the 1/(U T) association with 2 T
residence l12_tes uses for its own contacts, since the structure
gives geometry but no affinity or rate. Whether Arp7A can bind Tes
before Mena does is not resolved, so only the pair is bound here.
Arp7A is a spermatid protein and this cell has no subacrosomal layer;
it is a conditional pool at zero, as other specialized routes here
are, so nothing changes without it.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tes import masked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArpLimContact(SkaPairing):
    source = (
        "PMID 21278383 crystal structure of the Arp7A N-terminal "
        "extension on Tes LIM2-3. Assume one Arp7A per Tes:Mena pair "
        "with the 1/(U T) association and 2 T residence l12_tes "
        "assumes for its own contacts. No affinity reported."
    )


arp7a = cell.stock(cytosol, "available_actl7a", U)
ternary = cell.stock(cytosol, "actl7a_tes_mena", U)
parts: tuple[Component, ...] = (
    Access(pool=arp7a).named("l02_actl7a_access"),
    ArpLimContact(first=masked, second=arp7a, pair=ternary).named("l02_actl7a_tes_mena_contact"),
    synthesis(arp7a, 0 * U / T, source="Conditional spermatid Arp7A supply. Assumed."),
    degradation(arp7a, 0.05 / T, source="Assume a 20 T free lifetime. Not measured."),
)
# The ternary complex counts one Arp7A, one testin and one Mena EVH1
# unit. Vary Arp7A at matched testin and Mena and compare the free
# Mena left for the tether and the barbed-end adaptors.
start: dict[Stock, Quantity] = {arp7a: 0 * U, ternary: 0 * U}
