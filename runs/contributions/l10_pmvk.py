"""Feed the common IPP pool from an R-mevalonate 5-phosphate pulse.

At equal FPP compare GGPS1 versus dolichol extension as PMVK varies.
Each C6 substrate converted through MVD yields C5 plus CO2, spends two
ATP and returns two ADP. The first terminal phosphate enters IPP and
the second becomes inorganic phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ipp
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MevalonateCommitment(Component):
    source = (
        "Q15126 RHEA:16341. PMID 16519518 recombinant human PMVK "
        "supports reversibility. Select low-product forward pulse with "
        "apparent Km 25 micromolar R-5-phosphomevalonate and 0.26 mM "
        "ATP at local 100 micromolar/U. Assume independent saturation "
        "and 1/T maximal turnover. Human MVD P53602, PMID 3768305 "
        "chicken liver stoichiometry. Assume 1 U/T at unit MVD inputs "
        "with buffered Mg and proton exchange."
    )
    kinase: Stock = reads_amount(U)
    decarboxylase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    removal = parameter(1 / (U * U * T), nonnegative=True)
    _available = turnover * kinase * substrate / (0.25 * U + substrate)
    activate = cycle(rate=_available * atp / (2.6 * U + atp),
                     per_cycle=[move(1, substrate, intermediate), move(1, atp, adp)],
                     publish_extent=True)
    convert = cycle(rate=removal * decarboxylase * intermediate * atp,
                    per_cycle=[move(1, intermediate, product), move(1, atp, adp),
                               form(1, pi), form(1, gas)], publish_extent=True)


pmvk = cell.stock(cytosol, "active_pmvk", U)
mvd = cell.stock(cytosol, "active_mvd", U)
substrate = cell.stock(cytosol, "r_mevalonate_5_phosphate", U)
intermediate = cell.stock(cytosol, "r_mevalonate_5_diphosphate", U)
route = MevalonateCommitment(kinase=pmvk, decarboxylase=mvd, substrate=substrate,
                             intermediate=intermediate, product=ipp, atp=atp_c,
                             adp=adp_c, pi=phosphate_c, gas=gas)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (pmvk, mvd) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume maintenance of unit enzyme abundance."),
        degradation(enzyme, 0.05 / T, source="Borrow NSDHL illustrative 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {pmvk: 1 * U, mvd: 1 * U, substrate: 0 * U, intermediate: 0 * U}
