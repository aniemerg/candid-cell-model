"""P68036 and doi:10.1038/s41586-021-03197-9, structural studies
of neddylated SCF-ARIH1 complexes. PMC6975927 supports priming on
SCF-betaTrCP peptide substrates. Assume transfer to bound PER2 as a
conditional alternative to UBE2D. No direct lysine transfer by UBE2L3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_per2 import E2Exchange, bound, chain
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RBRPriming(Component):
    source = (
        "Assume competent SCF is neddylated. Borrow 1 T encounters "
        "at unit input, followed by 0.5 T per relay step to match "
        "the direct 1 T chemistry assumption. SCF retains the client "
        "until the existing UBE2R2 elongation sequence completes."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    handoff = parameter(2 / (U * T), nonnegative=True)
    transfer = parameter(2 / T, nonnegative=True)
    engage = cycle(rate=capture * ligase * client,
                   per_cycle=[spend(1, ligase), spend(1, client), form(1, assembled)])
    detach = cycle(rate=escape * assembled,
                   per_cycle=[spend(1, assembled), form(1, ligase), form(1, client)])
    relay = cycle(rate=handoff * assembled * charged,
                  per_cycle=[move(1, assembled, intermediate), move(1, charged, idle)])
    prime = cycle(rate=transfer * intermediate,
                  per_cycle=[spend(1, intermediate), form(1, product), form(1, ligase)])


idle = cell.stock(cytosol, "free_ube2l3", U)
charged = cell.stock(cytosol, "ube2l3_ub", U)
ligase = cell.stock(cytosol, "available_arih1", U)
assembled = cell.stock(cytosol, "arih1_scf_btrc_per2", U)
intermediate = cell.stock(cytosol, "arih1_ub_scf_btrc_per2", U)
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2l3"),
    RBRPriming(ligase=ligase, client=bound, assembled=assembled, charged=charged,
               idle=idle, intermediate=intermediate, product=chain[0]),
    Access(pool=idle).named("ube2l3_access"),
    Access(pool=ligase).named("arih1_access"),
    Access(pool=assembled).named("arih1_scf_access"),
    *(synthesis(s, 0 * U / T, source="Optional pulse of relay partners.") for s in (idle, ligase)),
    *(degradation(s, 0.1 / T, source="Borrow 10 T free UBE2R2 lifetime.") for s in (idle, ligase)),
)
start: dict[Stock, Quantity] = {
    idle: 0 * U, charged: 0 * U, ligase: 0 * U, assembled: 0 * U, intermediate: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_arih1 = measured_lifetime("ARIH1", ligase)
parts = life_arih1.renew(parts)
start.update(life_arih1.start)
