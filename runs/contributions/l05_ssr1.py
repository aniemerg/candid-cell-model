"""P43307 PMID 36697828 and doi:10.1038/ncomms14516. Resolve a
mammalian ER TRAP subset as one each of SSR1, SSR2, SSR3 and SSR4.
Use the conserved alpha/beta module before gamma and delta
incorporation as an assumed assembly order. No fixed preassociation
of the latter two required. Count membrane-inserted inputs as ER
surface inventory under the SEC61 cytosolic indexing convention.

Supply chains instead of intact TRAP units. At equal SEC61 channel
supply vary SSR1 and follow docking and soluble cargo translocation.
Count alpha and beta from the pair onwards, all four from TRAP
through assembled sites, cargo states and site retirement.

Q9UNL2. Resolve gamma synthesis from a short stable template pulse.
Assume pre-existing ER insertion capacity is permissive during
translation. Borrow SSR2 loading and completion rates and use its
existing beta chains. Compare proapelin and CDH1 channel access as
gamma supply varies. No calcium passage inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l06_sec61a1 import trap
from runs.contributions.l06_ssr2 import beta
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrapAssembly(Component):
    source = "Borrow 1 T per step at unit inputs and stable intermediate from SEC61 assembly."
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=binding * alpha * beta, per_cycle=[move(1, alpha, pair), spend(1, beta)])
    finish = cycle(rate=assembly * pair * gamma * delta,
                   per_cycle=[move(1, pair, complete), spend(1, gamma), spend(1, delta)],
                   publish_extent=True)


own = {i: cell.stock(cytosol, f"er_free_ssr{i}", U) for i in (1, 3, 4)}
alpha, gamma, delta = own.values()
chains = (alpha, beta, gamma, delta)
message = cell.stock(cytosol, "ssr3_mrna", U)
engaged = cell.stock(cytosol, "ssr3_ribosomes", U)
pair = cell.stock(cytosol, "er_ssr1_ssr2", U)
parts: tuple[Component, ...] = (
    TrapAssembly(alpha=alpha, beta=beta, gamma=gamma, delta=delta, pair=pair, complete=trap),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=gamma).named("translate_ssr3"),
    *(rule for i, s in own.items() for rule in (
        Access(pool=s).named(f"ssr{i}_access"),

        degradation(s, 0.05 / T, source="Borrow free SEC61A1 lifetime of 20 T."),
    )),
    *(synthesis(s, 0 * U / T, source="Optional ER delivery.") for s in (alpha, delta)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*own.values(), pair, message, engaged)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ssr1 = measured_lifetime("SSR1", alpha)
parts = life_ssr1.renew(parts)
start.update(life_ssr1.start)


life_ssr4 = measured_lifetime("SSR4", delta)
parts = life_ssr4.renew(parts)
start.update(life_ssr4.start)
