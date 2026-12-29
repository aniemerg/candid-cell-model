"""PDE1A-derived GMP can reach IMPDH1 instead of regenerating GDP.

Compare GUK1 turnover with GMPR on or off under fixed cGMP input.
Each GMP diverted contributes one IMP and one ammonium, oxidizing one
NADPH. Follow IMP through either branch in l12_impdh1 for purine balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l12_impdh1 import imp
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GMPReduction(Component):
    source = (
        "P36959 rows 254248 and 254258, RHEA:17185 reversed. Buffer protons. "
        "NCBI Gene 2766 supports reductive deamination. Borrow apparent "
        "GMP and NADPH Km of 17.4 and 26.6 µM from human GMPR2 (PMID "
        "12009299), uncertain for GMPR1. Assume local 20 µM/U, separable "
        "saturations without GTP regulation, 1/T per site at saturation "
        "and a 2/T GMP access limit across GUK1 and GMPR."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(0.87 * U)
    kd = parameter(1.33 * U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    deaminate = cycle(
        rate=maximum * enzyme * substrate / (km + substrate) * donor / (kd + donor),
        per_cycle=[move(1, substrate, product), move(1, donor, spent), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gmpr1", U)
route = GMPReduction(enzyme=active, substrate=gmp, product=imp, nitrogen=ammonium, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume steady replacement of one unit GMPR1."),
    degradation(active, 0.05 / T, source="Illustrative 20 T lifetime as for BLVRB."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
