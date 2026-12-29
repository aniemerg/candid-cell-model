"""UPB-P12035-Q99456. Corneal K3 and K12 build one filament pair.

PMID 9171831 (Irvine et al. 1997, Nat Genet; human families):
keratins K3 (type II) and K12 (type I) are expressed specifically in
corneal epithelium and form its intermediate filament scaffold. A
dominant change in either gene gives the same fragile epithelium, so
both chains are needed for one filament system. Only the pairing and
its tissue are taken from the paper. Variants are not modeled.

A conditional corneal epithelial pulse: one K12 and one K3 form a
dimer, two dimers pack into an incorporated tetramer, and each
tetramer exposes one contact in the accessible keratin site pool
(l12_ppl) that periplakin and the other filament partners draw on.
The scarcer chain limits filament and contacts, and unpaired chains
are lost. Both chains start at zero with no supply, so nothing
changes until a corneal cohort is added.

Assumed: the K1/K10 law of l12_krt10 with no mixed tetramers and
stable incorporation, and corneal filaments offering the same pooled
contact as epidermal ones. Use of those contacts by periplakin in
cornea is not established by the source. Chain totals are free +
dimer + 2 packed for each keratin.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krt10 import EpidermalAssembly, accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CornealAssembly(EpidermalAssembly):
    source = (
        "PMID 9171831 pairing. Rates assumed: K1/K10 pairing 1/(U T) "
        "and packing 0.5/(U T) from l12_krt10. One contact per "
        "incorporated tetramer is a capacity estimate."
    )


k12, k3, pair, packed = states = tuple(cell.stock(cytosol, label, U) for label in (
    "krt12_free", "krt3_free", "k3_k12_dimer", "filament_k3_k12_tetramers",
))
parts: tuple[Component, ...] = (
    CornealAssembly(type_one=k12, type_two=k3, pair=pair, packed=packed,
                    sites=accessible).named("l01b_krt3_krt12_assembly"),
    Access(pool=k12).named("l01b_krt12_free_access"),
    Access(pool=k3).named("l01b_krt3_free_access"),
    *(part for chain, label in ((k12, "K12"), (k3, "K3")) for part in (
        synthesis(chain, 0 * U / T, source=f"Conditional corneal {label} input."),
        degradation(chain, 0.05 / T, source="Borrow the 20 T unpaired keratin lifetime of l01_krt15."),
    )),
)
# Compare incorporated tetramers and accessible contacts as K3 or K12
# is lowered at fixed partner. Implemented and parse-checked only.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
