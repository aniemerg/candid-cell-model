"""AMDHD2 supplies substrate while depleting the GNPDA1 effector.

Compare F6P delivery to MPI at equal glucosamine 6-P and varying
GlcNAc6P. Each amino sugar gives one hexose phosphate and one ammonium.
Regulatory sampling does not spend a second GlcNAc6P. Assume a forward
pulse, rapid anomer exchange and buffered water.
"""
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
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume delivery matching unit active AMDHD2 supply."),
    degradation(active, 0.1 / T, source="Borrow AMDHD2 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# GNPDA1 (UniProt P46926, RHEA:12172) supplies the cytosol pool read by AminoSugarReturn.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GNPDA1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
