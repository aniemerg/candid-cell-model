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
        "and 1/T maximal turnover. MVD P53602 RHEA:23732, combine "
        "human recombinant apparent Km 7.4 micromolar R substrate "
        "(PMID 9392419 per UniProt) with 0.69 mM ATP (PMID 18823933). "
        "The latter study used racemic diphosphomevalonate, so omit "
        "its 28.9 micromolar mixture value. Borrow PMVK turnover and "
        "volume assumptions with buffered Mg and proton exchange."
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
    removal = parameter(1 / T, nonnegative=True)
    _available = turnover * kinase * substrate / (0.25 * U + substrate)
    activate = cycle(rate=_available * atp / (2.6 * U + atp),
                     per_cycle=[move(1, substrate, intermediate), move(1, atp, adp)],
                     publish_extent=True)
    _loaded = removal * decarboxylase * intermediate / (0.074 * U + intermediate)
    convert = cycle(rate=_loaded * atp / (6.9 * U + atp),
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
