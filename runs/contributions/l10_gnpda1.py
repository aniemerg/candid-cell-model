"""AMDHD2 supplies substrate while depleting the GNPDA1 effector.

Compare F6P delivery to MPI at equal glucosamine 6-P and varying
GlcNAc6P. Each amino sugar gives one hexose phosphate and one ammonium.
Regulatory sampling does not spend a second GlcNAc6P. Assume a forward
pulse, rapid anomer exchange and buffered water.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_amdhd2 import glcn6
from runs.contributions.l09_hexb import phosphate as glcnac6
from runs.contributions.l10_fbp2 import f6p
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AminoSugarReturn(Component):
    source = (
        "P46926 RHEA:12172. PMID 21807125 human isoform 1 at pH 8, "
        "30 C, CatLog paper/21807125. GlcNAc6P raises both apparent Km "
        "(0.27 to 16.5 mM) and turnover (0.14 to 228 per second). "
        "Use 1 mM/U and preserve turnover ratio with assumed maximum "
        "1/T. Interpolate the two limits with rapid effector occupancy "
        "at an assumed 1 U midpoint instead of fitting cooperative states."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _bound = effector / (1 * U + effector)
    _low = (0.14 / 228) * substrate / (0.27 * U + substrate)
    _high = substrate / (16.5 * U + substrate)
    eliminate = cycle(rate=turnover * enzyme * ((1 - _bound) * _low + _bound * _high),
                      per_cycle=[move(1, substrate, product), form(1, nitrogen)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_gnpda1_sites", U)
reaction = AminoSugarReturn(enzyme=active, substrate=glcn6, effector=glcnac6,
                            product=f6p, nitrogen=ammonium)
# GNPDA1 forms a 6-chain enzyme. Mature GNPDA1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
gnpda1_assembly = homomer(
    "GNPDA1", cytosol, active, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P46926 (GNPDA1), RHEA:12172. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(gnpda1_assembly.chain, 0.1 * U / T, source="Assume delivery matching unit active AMDHD2 supply."),
    degradation(active, 0.1 / T, source="Borrow AMDHD2 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# GNPDA1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "GNPDA1", gnpda1_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *gnpda1_assembly.parts)
start.update(gnpda1_assembly.start)
