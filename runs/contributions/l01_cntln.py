"""PMID 24554434. Proximal centlein links CEP250 and CEP68 in
human cells. Both centlein and CEP68 are in vitro NEK2A substrates.
Compare LRRC45 release with and without this competing linker at
matched kinase. Count one centlein through released phosphoprotein,
one CEP68 per intact linker and one NEK2 during catalytic occupancy.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ccdc102b import JointLinkerRelease, nek2, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentleinRelease(JointLinkerRelease):
    source = (
        "Start with CEP250-localized centlein and permissive anchor "
        "capacity. Assume modification of centlein alone suffices to "
        "disperse this pair. Borrow CCDC102B 1 T unit encounters, 2 T "
        "dwell and one ATP transfer at 1/T per occupied kinase at unit "
        "ATP. Omit secondary CEP68 phosphorylation in this pulse."
    )


first, second, joint, bound, released = (
    cell.stock(cytosol, name, U) for name in (
        "proximal_cntln", "free_cep68", "cntln_cep68", "nek2_cntln_cep68", "released_phospho_cntln",
    )
)
parts: tuple[Component, ...] = (
    CentleinRelease(first=first, second=second, joint=joint, kinase=nek2,
                    bound=bound, released=released, atp=atp_c, adp=adp_c),
    Access(pool=joint).named("cntln_pair_access"),
    # Linker pairing here and NEK2 marking in l12b_nek2_cep68 both claim the
    # free CEP68 pool, which carried no allocation policy. Add the one policy
    # here, in the owner's file, at the usual two uses per T.
    Access(pool=second).named("free_cep68_access"),
    Access(pool=bound).named("cntln_bound_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, joint, bound, released)}
