"""From folded ER connexin-43 to surface connexons of the modeled cell.

Supply six monomer units at the ER. Count ER, loaded, outbound and TGN
once plus six times mobile, tethered and surface. Include loaded in COPII
and tethered in exocyst balances. This cohort cannot supply l01_gjc2's
opposing cell. No inference of paired channels from surface delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat, l11_exocyst as ex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConnexonAssembly(Component):
    source = (
        "R-HSA-190662, PMID 19297523 endogenous-level Cx43 maturation "
        "before TGN assembly. Six folded GJA1 per homomeric connexon. "
        "Assume rapid completion after a limiting encounter in a dense "
        "membrane patch, with mean subunit exit in 2 T like Golgi "
        "dispatch. Use a continuous cohort approximation, no discrete "
        "threshold. Pool intra-Golgi transit with COPII delivery, and "
        "assume one exocyst-dependent carrier equivalent per hexamer."
    )
    subunits: Stock = reads_amount(U)
    packed: Stock = reads_amount(U)
    assembly = parameter(0.5 / T, nonnegative=True)
    oligomerize = cycle(rate=assembly * subunits / 6,
                        per_cycle=[spend(6, subunits), form(1, packed)], publish_extent=True)


er, loaded, outbound, tgn, mobile, held, surface = (
    cell.stock(cytosol, stage + "_gja1", U)
    for stage in ("folded_er", "copii_loaded", "golgi_bound", "tgn_monomer",
                  "mobile_hexamer", "tethered_hexamer", "surface_hexamer")
)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=tgn).named("gja1_export")
assembly = ConnexonAssembly(subunits=tgn, packed=mobile)
delivery = ex.Exocyst(mobile=mobile, free=ex.free, bound=held, membrane=surface,
                      ready=ex.ready, cis=ex.cis).named("gja1_delivery")
parts: tuple[Component, ...] = (export, assembly, delivery)
start: dict[Stock, Quantity] = {s: 0 * U for s in (er, loaded, outbound, tgn, mobile, held, surface)}
