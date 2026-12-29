"""Supply a vascular GJA4 message pulse. Compare Cx43 delivery as
Cx37 partitions between early assembly and monomer export. Count six
chains per ER hexamer and downstream hexamer, one per monomer, and
one coat slot per loaded particle. Stop at the unpaired surface.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr, l11_copii as coat, l11_exocyst as ex
from runs.contributions.l01_foxj2_gja1 import ConnexinMaturation
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gja1 import ConnexonAssembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyCx37(ConnexonAssembly):
    source = (
        "R-HSA-190682, PMID 22722762 partial ER oligomerization of "
        "retained Cx37 in HeLa cells. Assume two competing routes "
        "with early hexamer formation on the Cx43 2 T assembly scale "
        "and COPII capture at 0.9/(U T). Do not transfer a retained "
        "fraction to freely trafficking cells. Assume remaining monomers "
        "assemble in TGN, homomers only. Early assembly uses one coat "
        "slot per six chains. Late assembly uses six prior slots."
    )


message, inactive, engaged, precursor, er, early, single, cluster, monomers, hexamers, tgn, mobile, held, surface = states = tuple(
    cell.stock(cytosol, "gja4_" + stage, U) for stage in (
        "mrna", "inactive_mrna", "ribosomes", "nascent", "er_monomer", "er_hexamer",
        "loaded_monomer", "loaded_hexamer", "outbound_monomer", "outbound_hexamer",
        "tgn_monomer", "mobile_hexamer", "tethered_hexamer", "surface_hexamer",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("gja4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_gja4"),
    ConnexinMaturation(precursor=precursor, mature=er).named("fold_gja4"),
    Access(pool=er).named("gja4_er_access"),
    EarlyCx37(subunits=er, packed=early),
    coat.Budding(cargo=early, capacity=coat.free, loaded=cluster, outbound=hexamers,
                 arrived=mobile).named("gja4_hexamer_export"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=single, outbound=monomers,
                 arrived=tgn).named("gja4_subunit_export"),
    ConnexonAssembly(subunits=tgn, packed=mobile).named("late_gja4_assembly"),
    ex.Exocyst(mobile=mobile, free=ex.free, bound=held, membrane=surface,
               ready=ex.ready, cis=ex.cis).named("gja4_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
