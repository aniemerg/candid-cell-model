"""Q99426 with Q9H2C0. PMID 16303566: gigaxonin binds TBCB and
drives its ubiquitin-proteasome degradation. Without functional
gigaxonin TBCB accumulates, and excess TBCB destroys the microtubule
network. The contact is substrate recognition by a CUL3 adaptor,
not a stable assembly.

Tag free TBCB on the existing CUL3-gigaxonin ligase of
l12_gan_map1b and pass it to the shared proteasome. TBCB had no
loss route. Free TBCB feeds alpha-tubulin capture (l01_tbcb), B:E
splitting of resting dimers (l01_tbcb_split) and p150 sequestration
(l12_tbcb_p150), so each of these now responds to gigaxonin. MAP1B
light chain and TBCB use the same ligase, ubiquitin packages and
proteasome slots. The route is off without a gigaxonin pulse.

At steady TBCB supply compare free TBCB, dimer splitting and
polymer with and without gigaxonin. Count tagged and proteasome-
bound TBCB in the cofactor total and one ubiquitin package per
tag. Cofactor already holding alpha-tubulin or TBCE is not tagged.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tbcb import tbcb
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l12_gan_map1b import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class GigaxoninTbcb(Tagging):
    source = (
        "PMID 16303566 gives recognition, ubiquitination and "
        "proteasome dependence. No rate constant is taken from it. "
        "Borrow the MAP1B light chain convention, one precharged "
        "ubiquitin package per client and 1/(U^2 T) dilute transfer "
        "on the paired CUL3-RBX1 gigaxonin set. Ligase is retained."
    )


tagged, held, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "tagged_tbcb", "proteasome_tbcb", "tbcb_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    GigaxoninTbcb(ligase=active, donor=donor, client=tbcb, tagged=tagged).named("l01_gan_tbcb_tag"),
    Delivery(extracted=tagged, available=free, occupied=held).named("l01_deliver_tbcb"),
    Process(bound=held, free=free, products=products).named("l01_process_tbcb"),
    synthesis(tbcb, 0 * U / T, source=(
        "Optional steady TBCB supply for the accumulation comparison. "
        "No Translation makes TBCB here. Gigaxonin is its only loss."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
