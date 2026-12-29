"""Q9HCH0. PMIDs 26485573 and 26549230. Human cell studies link
CEP169 to CDK5RAP2-dependent lattice stabilization and to centrosome
departure upon CDK1 phosphorylation. Model the subset protecting
centrosomal microtubules. CDK5RAP2 stays at the centrosome and
available for gamma recruitment. Exclude noncentrosomal tip visits.

Compare accessible lattice and MAP4 loading across CDK1 pulses at
fixed CDK5RAP2. Count one terminal dimer per bound CEP169. Released
phosphoprotein retains one effective phosphate during this window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ireb2 import pair, atp_c, adp_c
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lrrk1 import scaffold, marked, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentrosomalProtection(Component):
    source = (
        "Assume dilute CEP169 sampling excess local CDK5RAP2 with "
        "1 U half-effect across the three LRRK1-route states. Use "
        "MAP4 contact scales and 1 T CDK1 transfer at unit ATP and "
        "kinase. Represent a limiting mark among seven candidates, "
        "without claiming single-site sufficiency."
    )
    mobile: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=on * mobile * lattice * (plain + primed + loaded)
                    / (1 * U + plain + primed + loaded),
                    per_cycle=[move(1, mobile, held), spend(1, lattice)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, mobile), form(1, lattice)])
    evict = cycle(rate=transfer * held * kinase * atp, publish_extent=True,
                  per_cycle=[move(1, held, released), form(1, lattice), move(1, atp, adp)])


mobile, held, released = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_cep169", "centrosomal_cep169_lattice", "cdk1_released_cep169",
))
parts: tuple[Component, ...] = (
    CentrosomalProtection(mobile=mobile, plain=scaffold, primed=marked, loaded=bound,
                          lattice=polymer, held=held, released=released,
                          kinase=pair, atp=atp_c, adp=adp_c),
    Access(pool=held).named("centrosomal_cep169_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
