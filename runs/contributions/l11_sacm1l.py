"""SAC1 redistribution changes which side of OSBP loses PI4P.

Set export.capture to 0.9/(U T) for permissive ER exit. Compare OSBP
sterol exchange and ER PI production while varying ARF1. Count one
enzyme in each transit or resident stock, plus ER supply minus loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_orp6 import sac1
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arf1 import active
from runs.contributions import l11_copi as retro, l11_copii as forward
from runs.contributions.l11_osbp import pip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiSac(Component):
    source = (
        "Q9NTJ5 RHEA:55652 PMID 26056309 COPII and 14-3-3 dependent "
        "SAC1 export. Assume limiting signal absent by default, rapid "
        "adaptor capture when enabled. Borrow COPI 0.5/(U² T) capture "
        "for retrieval and 2/T access for competition with ER loss and "
        "OSBP lipid exchange. Apply l05_orp6 cis hydrolysis at the same "
        "2/T unit enzyme scale to accessible Golgi PI4P. Water buffered. "
        "Only ER SAC1 renewed over this pulse."
    )
    er: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    hydrolysis = parameter(2 / (U * T), nonnegative=True)
    protein_access = share(er, capacity=ceiling * er, grant=proportional)
    lipid_access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    convert = cycle(rate=hydrolysis * enzyme * substrate,
                    per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


loaded, outbound, golgi, coated, inbound, product = (
    cell.stock(cytosol, name, U) for name in
    ("copii_sac1", "golgi_bound_sac1", "golgi_sac1", "copi_sac1", "er_bound_sac1", "golgi_pi")
)
export = forward.Budding(cargo=sac1, capacity=forward.free, loaded=loaded, outbound=outbound,
                         arrived=golgi, capture=0 / (U * T)).named("sac1_export")
retrieve = retro.CopiRetrieval(donor=golgi, free=retro.free, coated=coated, inbound=inbound,
                                destination=sac1, arf=active, recognition=0.5 / (U * U * T)).named("sac1_return")
parts: tuple[Component, ...] = (
    export, retrieve, GolgiSac(er=sac1, enzyme=golgi, substrate=pip, product=product, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (loaded, outbound, golgi, coated, inbound, product)}
