"""Connect an optional basal epithelial program to existing keratin contacts.

Q9H3D4 GO:0001228. K14 enhancer binding and expression experiments
(PMID 17159913) support DeltaNp63 specifically. Count binding-competent
sets, keeping other enhancer partners implicit. Borrow open-site kinetics
from NKX2-8. Give this abundant keratin a hypothetical 1% of background
Pol II weight at saturation. Fold processing into arrival, then use
common message lifetime and ribosome rules.

Recombinant human K5/K14 dimers and tetramers (PMID 1694855) motivate
using the existing epidermal packing law with a separate basal pair.
Assume the same contact yield as K1/K10. No exchange between pairs.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_nkx28 as sites, l12_krt10 as epidermis
from runs.contributions import transcription as tx, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class K14Enhancer(sites.PromoterBinding):
    source = "PMID 17159913. Resolve the DeltaNp63-dependent enhancer fraction."


class K14Induction(mnt.MNTTemplate):
    source = "Q9H3D4. Occupied enhancer weight gives the KRT14 completion share."


class BasalAssembly(epidermis.EpidermalAssembly):
    source = "PMID 1694855. Pair K14 with K5 before incorporation in tetramer equivalents."


factor = cell.stock(nucleus, "available_deltanp63", U)
vacant = cell.stock(nucleus, "krt14_free_enhancer", U)
bound = cell.stock(nucleus, "krt14_deltanp63", U)
message = cell.stock(cytosol, "krt14_mrna", U)
inactive = cell.stock(cytosol, "krt14_inactive_mrna", U)
engaged = cell.stock(cytosol, "krt14_ribosomes", U)
k14 = cell.stock(cytosol, "krt14_free", U)
k5 = cell.stock(cytosol, "krt5_free", U)
pair = cell.stock(cytosol, "k5_k14_dimer", U)
packed = cell.stock(cytosol, "k5_k14_tetramers", U)
parts: tuple[Component, ...] = (
    K14Enhancer(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    K14Induction(
        productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
        available=bound, message=message,
    ),
    tr.MessageDecay(message=message, inactive=inactive).named("krt14_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=k14).named("krt14_translation"),
    BasalAssembly(type_one=k14, type_two=k5, pair=pair, packed=packed, sites=epidermis.accessible),
)
# K5 in illustrative excess, no supplied transcription factor in the reference.
start: dict[Stock, Quantity] = {
    factor: 0 * U, vacant: 0.01 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U,
    engaged: 0 * U, k14: 0 * U, k5: 1 * U, pair: 0 * U, packed: 0 * U,
}
