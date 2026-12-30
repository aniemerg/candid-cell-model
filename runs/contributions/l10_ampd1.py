"""In the PYGM muscle pulse, more AMPD1 drains the AMP signal
supporting phosphorylase b while supplying IMP to ADSS2 or IMPDH1.
One purine stays in the nucleotide pool and one nitrogen becomes
ammonium. Count AMP+IMP during this reaction, with water and H+ buffered.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l12_impdh1 import imp
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleAmpDrain(Component):
    source = (
        "P23109 RHEA:14777 PMID 11102975. Borrow sigmoidal AMP "
        "dependence from rabbit skeletal muscle (PMID 970034). Hold "
        "K+ fixed. Assume Hill exponent 2 with midpoint 1 U, twice "
        "the illustrative PYGM activation midpoint, and 1/T per "
        "active site as in the guanine nucleotide deamination branch."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _square = substrate * substrate
    deaminate = cycle(rate=maximum * enzyme * _square / (midpoint * midpoint + _square),
                      per_cycle=[move(1, substrate, product), form(1, nitrogen)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_ampd1", U)
route = MuscleAmpDrain(enzyme=active, substrate=amp, product=imp, nitrogen=ammonium)
# AMPD1 forms a 4-chain enzyme. Mature AMPD1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ampd1_assembly = homomer(
    "AMPD1", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=0.2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P23109 (AMPD1), RHEA:14777. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(ampd1_assembly.chain, 0 * U / T, source="Optional muscle pulse only."),
    degradation(active, 0.05 / T, source="Borrow illustrative CKM lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *ampd1_assembly.parts)
start.update(ampd1_assembly.start)
