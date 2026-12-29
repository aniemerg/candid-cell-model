"""Compare matched MRAP1 and MRAP2 inputs competing for the same MC2R.

Count surface receptors including both ACTH-bound states. Compare cAMP
to total delivery at limiting ACTH. Each paired receptor retains its
accessory site, and either occupied state holds one ACTH.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_mrap as adrenal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativeEscort(adrenal.AdrenalDelivery):
    source = (
        "Q96G30 PMID 20371771 mammalian expression assays. MRAP2 "
        "supports MC2R surface localization while competing with MRAP1 "
        "and lowering ACTH potency. Match ER binding, delivery and "
        "occupied Gs activity to MRAP1. Represent reduced affinity by "
        "a provisional tenfold faster ligand off-rate (5/T). No fit "
        "of cellular cAMP potency to microscopic dissociation. Assume "
        "mutually exclusive accessory sites in coexpressing cells."
    )


accessory, paired, loaded, outbound, golgi, surface, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_mrap2_sites", "er_mc2r_mrap2", "copii_mc2r_mrap2", "outbound_mc2r_mrap2",
        "golgi_mc2r_mrap2", "surface_mc2r_mrap2", "acth_mc2r_mrap2",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=adrenal.receptor).named("mc2r_escort_choice"),
    Access(pool=adrenal.ligand).named("acth_receptor_access"),
    AlternativeEscort(receptor=adrenal.receptor, accessory=accessory, paired=paired, golgi=golgi,
                      surface=surface, ligand=adrenal.ligand, occupied=occupied, gs=adrenal.trimer,
                      alpha=adrenal.active, partners=adrenal.partner, donor=adrenal.gtp,
                      displaced=adrenal.gdp, escape=5 / T),
    adrenal.Budding(cargo=paired, capacity=adrenal.free, loaded=loaded, outbound=outbound,
                    arrived=golgi).named("mc2r_mrap2_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
