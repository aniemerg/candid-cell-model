"""Human-GEM 2.2.0 MAR12081 (CC BY 4.0), RHEA:33564.
Use the SPHK2 assignment of PMC5380038 for the mammalian
degradation route in place of the model's SPHK1 candidate.
Compare PCYT2 input with varying sphingosine in a short free
phytosphingosine pulse. Spend one ATP per retained phosphate,
then split C18 into phosphoethanolamine and 2-hydroxy C16.
Do not pool this aldehyde with hexadecanal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l06_sphk2 as sk, l12_sgpl1 as ly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhytoCleavage(Component):
    source = (
        "PMC5380038. Assume tracer use of residual cytosolic SPHK2 "
        "after sphingosine and sphinganine with 1 U half response. "
        "Borrow SGPL1 dilute 1/(U T) PLP cleavage. Buffer Mg and H+."
    )
    enzyme: Stock = reads_amount(U)
    lyase: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    dha: Stock = reads_amount(U)
    phyto: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    _residual = sk.kinase.activity * enzyme * atp * (1 * U) / (lipid + 2 * dha + 1 * U)
    convert = cycle(rate=_residual * phyto / (half + phyto),
                    per_cycle=[move(1, phyto, product), move(1, atp, adp)], publish_extent=True)
    split = cycle(rate=ly.supply.cleavage * lyase * product,
                  per_cycle=[move(1, product, head), form(1, aldehyde)], publish_extent=True)


base, phosphate, aldehyde = states = tuple(cell.stock(cytosol, name, U) for name in (
    "phytosphingosine", "phytosphingosine_1_phosphate", "2_hydroxyhexadecanal",
))
parts: tuple[Component, ...] = (
    PhytoCleavage(enzyme=sk.active, lyase=ly.sgpl1, lipid=sk.sk.lipid, dha=sk.sphinganine,
                  phyto=base, atp=sk.atp_c, adp=sk.adp_c, product=phosphate,
                  head=ly.phosphoethanolamine, aldehyde=aldehyde),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
