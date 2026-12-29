"""R-HSA-2533874. PMID 15967115 supports MT1-MMP cleavage
of alpha5 in laminin-10. Follow MMP14 on accessible extracellular
laminin-511. Reuse beta1:gamma1 ER pairs and alpha5 shared with
521 and 523. Chain-level hepatocyte half-lives do not determine
whole trimer turnover. Compare intact nidogen recruitment with
matched inputs and different MMP14 availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_bcam import alpha, nidogen
from runs.contributions.l01_laminin311 import dimer
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l02_mmp14 import monomer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nidogen221 import NidogenRetention221
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Laminin511Assembly(Component):
    source = (
        "PMID 9294185 supports beta-gamma pairing first for 111. "
        "Extrapolate to 511 using the 521 unit assembly time. "
        "Match the 221 gamma1-dependent nidogen route after export."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=rate_constant * chain * pair,
                   per_cycle=[move(1, pair, product), spend(1, chain)])


class Laminin511Processing(CollagenaseThree):
    source = (
        "Borrow MMP14 capture 1/(U T) and 5 T residence for one "
        "surface enzyme and one secreted trimer. Retain all chains "
        "as one processed set. Restrict nidogen route to intact "
        "material without asserting loss of gamma1 binding."
    )


trimer, loaded, outbound, golgi, secreted, matrix, held, processed = states = tuple(
    cell.stock(cytosol, "laminin511_" + name, U) for name in
    ("er", "copii", "outbound", "golgi", "secreted", "nidogen", "mmp14", "cut_alpha5")
)
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("lamb1_lamc1_access"),
    Access(pool=secreted).named("laminin511_access"),
    Laminin511Assembly(chain=alpha, pair=dimer, product=trimer),
    coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("laminin511_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("laminin511_secretion"),
    NidogenRetention221(soluble=secreted, linker=nidogen, retained=matrix).named("laminin511_retention"),
    Laminin511Processing(free=monomer, substrate=secreted, held=held, product=processed),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
