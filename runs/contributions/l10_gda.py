"""Q9Y2T3 RHEA:14665. GDA draws on free guanine from TGT, PNP or ENBT1.

PMID 10075721, human guanine deaminase Km 9.5 µM per UniProt.
Assume 100 µM/U as for the IMP branch, giving 0.095 U. Track the
purine ring in xanthine and recover one nitrogen as ammonium. Include
xanthine and HPRT1 products when summing guanine equivalents.
Buffer water and protons. No further oxidation inferred.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l06_queuine import guanine
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GuanineDeamination(Component):
    source = (
        "Assume competent metal-loaded enzyme with maximal 1/T "
        "turnover comparable to the HPRT1 unit-input reference. "
        "ENBT1 allocation covers competing free base sinks."
    )
    enzyme: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    deaminate = cycle(
        rate=turnover * enzyme * base / (0.095 * U + base),
        per_cycle=[spend(1, base), form(1, product), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gda", U)
xanthine = cell.stock(cytosol, "xanthine", U)
reaction = GuanineDeamination(enzyme=active, base=guanine, product=xanthine, nitrogen=ammonium)
# GDA forms a 2-chain enzyme. Mature GDA counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
gda_assembly = homomer(
    "GDA", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9Y2T3 (GDA), RHEA:14665. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free GDA chains for the assembly route.
expression_birth = expression_sources.supply(
    "GDA", gda_assembly.chain, 0.1 * U / T,
    source='Assume balanced maturation at 1 U active enzyme.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, xanthine: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *gda_assembly.parts)
start.update(gda_assembly.start)
