"""O00154 RHEA:67680 PMID 10578051. Select cytosolic ACOT7
and the preferred C16 substrate of human thioesterase. Restrict
to accessible palmitoyl-CoA. Membrane-esterified lipid is not
a substrate. No mitochondrial enzyme fraction implied.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class LongAcylHydrolysis(Component):
    source = (
        "Use competent active sites and buffer water and protons. "
        "Choose unit substrate midpoint and one turnover per T "
        "at saturation, giving half a unit per T at unit inputs. "
        "Ignore product inhibition during initial hydrolysis."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(
        rate=turnover * enzyme * ester / (1 * U + ester),
        per_cycle=[move(1, ester, acid), form(1, free)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_acot7", U)
route = LongAcylHydrolysis(enzyme=active, ester=acyl_c, acid=palmitate, free=coa)
# ACOT7 forms a 6-chain enzyme. Mature ACOT7 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
acot7_assembly = homomer(
    "ACOT7", cytosol, active, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    particles=False, association=0.5 / (U * T),
    dissociation=0.025 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB O00154 (ACOT7), RHEA:67680, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free ACOT7 chains for the assembly route.
expression_birth = expression_sources.supply(
    "ACOT7", acot7_assembly.chain, 0 * U / T,
    source='Optional cytosolic enzyme pulse.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Assume 20 T lifetime relative to 1 T turnover."),
)
# Compare CPT1 delivery at equal C16 input. Each hydrolysis recovers
# one CoA. Repeated activation costs another ATP to AMP plus PPi.
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *acot7_assembly.parts)
start.update(acot7_assembly.start)
