"""Final 5.8S trimming on an existing uL15-containing particle.

Q8IV48 GO:0000460 and GO:0005730. Mouse Eri1-deficient ribosomes carry
extended 5.8S, and active Eri1 restores the mature end in vitro and in
cells (doi:10.1038/nsmb.1417). Human and mouse nucleolar enrichment
motivates a nuclear route, without resolving the exact site of trimming.
Extended forms can reach ribosomes. Keep l06_rpl27a.assembly.finish
as the alternative exit and count trimmed particles by this extent.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, reads_amount
from runs import expression_sources
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, proportional, share
from runs.contributions import l05_processome as ss, l06_rpl27a as large


class Trim58S(Component):
    source = (
        "Q8IV48. Pool export with end processing. Assume successful trimming "
        "can shorten residence, adding 0.25/T at 0.25 U enzyme to the basal "
        "1/T. This kinetic advantage is hypothetical. Count rRNA sets, "
        "omitting excised terminal residues."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    trim = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(particle, capacity=ceiling * particle, grant=proportional)
    finish = flow(source=particle, target=spare, rate=trim * enzyme * particle, publish_total=True)


eri1 = cell.stock(nucleus, "nucleolar_eri1", U)
processing = Trim58S(enzyme=eri1, particle=large.particle, spare=ss.spare)
supply = synthesis(eri1, 0.025 * U / T, source="Assume steady nucleolar supply at 0.25 U.")
loss = degradation(eri1, 0.1 / T, source="Assume 10 T lifetime versus 1 T particle transit.")
parts: tuple[Component, ...] = (processing, supply, loss)
start: dict[Stock, Quantity] = {eri1: 0.25 * U}


# ERI1 (UniProt Q8IV48) supplies the nucleus pool read by Trim58S.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ERI1", eri1, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
