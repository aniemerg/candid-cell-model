"""O15042. Cell Reports 25 (2018) 726-736.e7, S2211124718314864.
Mouse and human cell evidence supports association and reciprocal
protein stabilization of RBM17, U2SURP and CHERP. Resolve a
1:1:1 cohort. Assume similar access of free and assembled RBM17
to HNRNPH1 intron 7, with stabilization through protection from
free loss only. No direct substrate specificity of CHERP inferred.

Compare equal RBM17 pulses with and without the two partners.
Follow later hnRNP H availability to INSR and U2 engagement.
Include trimer and either occupied state in RBM17 accounting.
Return one intact trimer after one RNA and one intron are released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l04_rbm17 as short
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Rbm17Protection(Component):
    source = "Assume 1 T assembly at unit partners and 2 T residence as for CD44 cofactors."
    rbm: Stock = reads_amount(U)
    surp: Stock = reads_amount(U)
    cherp: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=assembly * rbm * surp * cherp,
                 per_cycle=[move(1, rbm, trimer), spend(1, surp), spend(1, cherp)])
    separate = cycle(rate=off * trimer,
                     per_cycle=[move(1, trimer, rbm), form(1, surp), form(1, cherp)])


surp, cherp, trimer, held = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "available_u2surp", "available_cherp", "rbm17_u2surp_cherp", "hnrnph1_u2_rbm17_trimer",
    )
)
parts: tuple[Component, ...] = (
    Rbm17Protection(rbm=short.factor, surp=surp, cherp=cherp, trimer=trimer),
    Access(pool=short.pre).named("hnrnph1_i7_access"),
    Access(pool=trimer).named("rbm17_trimer_access"),
    short.ShortIntron(factor=trimer, u2=short.free_u2, pre=short.pre, held=held,
                      joined=short.joined, intron=short.intron).named("hnrnph1_protected_rbm17"),
    *(rule for protein in (short.factor, surp, cherp) for rule in (
        Access(pool=protein).named(protein.key.replace(".", "_") + "_pulse_access"),
        synthesis(protein, 0 * U / T, source="Optional supplied nuclear cohort."),
        degradation(protein, 0.1 / T, source="Assume free lifetime 10 T as for RBM39."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# U2SURP (UniProt O15042, GO:0005686) supplies the nucleus pool read by Rbm17Protection.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_u2surp = measured_lifetime("U2SURP", surp)
parts = life_u2surp.renew(parts)
start.update(life_u2surp.start)
expression_birth = expression_sources.replace_supply(
    parts, "U2SURP", life_u2surp.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
