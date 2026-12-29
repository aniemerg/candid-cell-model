"""Link the CRYL1 pentose pulse to RPEL1 through free xylitol.

At matched L-gulonate, compare D-xylulose 5-phosphate supply at two
active DCXR abundances. One pentose crosses each step with NADPH
oxidation, NAD reduction and ATP conversion to ADP in that order.
Separate free L and D isomers. Restrict to net forward initial flux
at low product in a cytosolic glucuronate pathway context.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_rpel1 import xylulose as x5p
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_cryl1 import xylulose
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PentoseConversion(Component):
    source = (
        "Q7Z4W1, R-HSA-5661240. PMID 11882650 at pH 7.0, 25 C: apparent "
        "Km 0.21 mM L-xylulose and 0.002 mM NADPH. Assume 0.1 mM/U "
        "locally and separable saturation, 1/T maximum per active site. "
        "R-HSA-5662471 and R-HSA-5662466 for SORD and XYLB. Assume "
        "1/T per site at unit inputs for dilute downstream substrates, "
        "no competing polyols, buffered Mg and protons. Track active "
        "sites in assembled tetramers for DCXR and SORD."
    )
    reductase: Stock = reads_amount(U)
    oxidase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    polyol: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    km = parameter(2.1 * U)
    kp = parameter(0.02 * U)
    maximum = parameter(1 / T, nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylation = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=maximum * reductase * left / (km + left) * donor / (kp + donor),
                   per_cycle=[move(1, left, polyol), move(1, donor, spent)], publish_extent=True)
    oxidize = cycle(rate=oxidation * oxidase * polyol * acceptor,
                    per_cycle=[move(1, polyol, right), move(1, acceptor, reduced)], publish_extent=True)
    trap = cycle(rate=phosphorylation * kinase * right * atp,
                 per_cycle=[move(1, right, pentose), move(1, atp, adp)], publish_extent=True)


dcxr, sord, xylb, xylitol, d_xylulose = (
    cell.stock(cytosol, name, U) for name in (
        "active_dcxr_sites", "active_sord_sites", "active_xylb", "xylitol", "d_xylulose",
    )
)
route = PentoseConversion(
    reductase=dcxr, oxidase=sord, kinase=xylb, left=xylulose, polyol=xylitol,
    right=d_xylulose, pentose=x5p, donor=nadph, spent=nadp, acceptor=nad,
    reduced=nadh, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (dcxr, sord, xylb) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply of one unit of active sites."),
        degradation(enzyme, 0.05 / T, source="Illustrative 20 T active lifetime."),
    )),
)
start: dict[Stock, Quantity] = {dcxr: 1 * U, sord: 1 * U, xylb: 1 * U, xylitol: 0 * U, d_xylulose: 0 * U}
