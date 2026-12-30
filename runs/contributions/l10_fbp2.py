"""A finite cytosolic fructose bisphosphate pulse. No tissue assignment.

O00757 GO:0042132 TAS row 19694. Buffered Mg and water. Human ALDOA
UniProt P04075 supplies forward cleavage stoichiometry. PMID 10964712
muscle enzyme assays found AMP I0.5 shifted from 0.06 to 0.65 microM
at 10 microM muscle aldolase. Borrow the ratio only as a limiting fold
change. Assume free I0.5 0.1 U and half association at 1 U ALDOA.
Ignore reverse aldol condensation during this product-poor pulse.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HexosePartition(Component):
    source = (
        "Assume equal first-order hazards of 0.5/T at unit active enzymes "
        "without AMP, and proportional sharing above one pool per T."
    )
    phosphatase: Stock = reads_amount(U)
    aldolase: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    hexose: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    cleavage = parameter(0.5 / (U * T), nonnegative=True)
    fold = parameter(0.65 / 0.06 - 1, nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling * substrate, grant=proportional)
    hydrolyze = cycle(
        rate=hydrolysis * phosphatase * substrate / (
            1 + inhibitor / ((0.1 * U) * (1 + fold * aldolase / (aldolase + 1 * U)))
        ),
        per_cycle=[spend(1, substrate), form(1, hexose), form(1, phosphate)],
        publish_extent=True,
    )
    split = cycle(
        rate=cleavage * aldolase * substrate,
        per_cycle=[spend(1, substrate), form(1, aldehyde), form(1, ketone)],
        publish_extent=True,
    )


fbp = cell.stock(cytosol, "fructose_1_6_bisphosphate", U)
f6p = cell.stock(cytosol, "fructose_6_phosphate", U)
gap = cell.stock(cytosol, "glyceraldehyde_3_phosphate", U)
dhap = cell.stock(cytosol, "dihydroxyacetone_phosphate", U)
fbp2 = cell.stock(cytosol, "active_fbp2", U)
aldoa = cell.stock(cytosol, "active_aldoa", U)
partition = HexosePartition(phosphatase=fbp2, aldolase=aldoa, inhibitor=amp, substrate=fbp,
                            hexose=f6p, phosphate=phosphate_c, aldehyde=gap, ketone=dhap)
parts: tuple[Component, ...] = (
    partition,
    *(part for enzyme in (fbp2, aldoa) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume replacement balances initial loss."),
        degradation(enzyme, 0.1 / T, source="Assume mean lifetime 10 T."),
    )),
)
# Starting pulse with no downstream products in this cohort.
start: dict[Stock, Quantity] = {
    fbp: 1 * U, f6p: 0 * U, gap: 0 * U, dhap: 0 * U, fbp2: 1 * U, aldoa: 1 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_aldoa = measured_lifetime("ALDOA", aldoa)
parts = life_aldoa.renew(parts)
start.update(life_aldoa.start)
