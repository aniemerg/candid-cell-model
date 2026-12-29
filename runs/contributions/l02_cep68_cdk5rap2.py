"""OPR-Q76N32-O95613. CEP68 holds its own pool of CDK5RAP2, the one
PCNT does not bind.

PMID 25503564 (Pagan et al. 2015, Nat Cell Biol; human cells): Cep68,
an intercentrosomal linker protein, forms a complex with Cep215
(CDK5RAP2) and PCNT, two pericentriolar material proteins involved in
centriole engagement, and Cep68 and PCNT bind to different pools of
Cep215. Cep68 is degraded in prometaphase by SCF-betaTrCP after PLK1
phosphorylation on Ser332, and the authors propose that its
degradation lets Cep215 leave the peripheral material while PCNT
cleavage removes Cep215 from the core.

That separation of pools is the step coded here. PCNT binds the
centrosomal CDK5RAP2 of l12_lrrk1 in l12_pcnt_nin, where the pair
goes on to recruit ninein and anchor an astral end. CEP68 is given
the other pool, the mobile CDK5RAP2 that l12_cep72 carries to the
centrosome on CEP72:SPAG5 satellites, so a CEP68-held scaffold never
reaches the core.

What changes downstream of PCNT: fewer scaffolds arrive, so fewer
PCNT:CEP215 pairs form, less ninein is recruited, fewer astral ends
are anchored and the CEP152 enrichment that each arrival drives in
l12_cep72 falls as well. Both pools keep their policies with their
owners.

Not coded: the degradation arm. PLK1 marking of Ser332 and
SCF-betaTrCP recognition would need a centrosomal betaTrCP route this
cell does not have, and PCNT cleavage by separase is likewise absent,
so the mitotic release of both pools is unknown here, not zero; this
file gives only the complex the edge names. Assumed: one CDK5RAP2 per
CEP68, 1/(U T) encounter and 2 T residence, the values the
neighbouring centrosomal contacts use. Hepatocyte PCNT 8.6e3 copies
per cell (PMID 35579278, row 2867) sets no U. CEP68 is absent by
default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep72 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LinkerHold(SkaPairing):
    source = (
        "PMID 25503564 Cep68 in a complex with Cep215, on a pool "
        "distinct from the PCNT-bound one. Assume one CDK5RAP2 per "
        "CEP68, 1/(U T) encounter and 2 T residence as for the other "
        "centrosomal contacts. No affinity reported."
    )


cep68 = cell.stock(cytosol, "available_cep68", U)
held = cell.stock(cytosol, "cep68_cdk5rap2", U)
parts: tuple[Component, ...] = (
    Access(pool=cep68).named("l02_available_cep68_access"),
    Access(pool=held).named("l02_cep68_cdk5rap2_access"),
    LinkerHold(first=cep68, second=mobile, pair=held).named("l02_cep68_cdk5rap2_hold"),
    synthesis(cep68, 0 * U / T, source="Conditional CEP68 cohort. Assumed."),
    degradation(cep68, 0.05 / T, source="Assume a 20 T free lifetime, with no mitotic route coded."),
)
# Held counts one CEP68 and one mobile CDK5RAP2. Vary CEP68 at matched
# satellite sets and compare PCNT:CEP215 pairs, anchored astral ends
# and parental CEP152.
start: dict[Stock, Quantity] = {cep68: 0 * U, held: 0 * U}
