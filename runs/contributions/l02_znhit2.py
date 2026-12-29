"""Q15029 and Q9H6T3, PMID 28561026. ZNHIT2 promotes recovery of
EFTUD2 and PRPF8 with RPAP3. Select adapter-mediated presentation
of the l04_prpf8 pair after SmE commitment via l03_snrpe. Use the
existing aggregate U5 allotment without inferring that all partners
are already bound to RNA. Keep its original basal capture available
for unresolved background. Set l02_rpap3.u5.capture to zero for
the fully resolved comparison.

Compare nuclear U5 arrival and competing Pol II maturation across
ZNHIT2 inputs. Count one EFTUD2:GTP and PRPF8 per U5 allotment
through presented, RPAP3-bound and nuclear stages. Return ZNHIT2
at capture. Only the existing downstream maturation consumes ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_paq import paqosome
from runs.contributions.l02_rpap3 import u5_sets, u5_bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZnhitPresentation(Component):
    source = (
        "Assume one transient adaptor per client set with PRPF8 "
        "unit association and 2 T escape. Borrow RPAP3 capture rate. "
        "Physical order and stoichiometry unresolved."
    )
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    machine: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5/T, nonnegative=True)
    transfer = parameter(1 / (U*T), nonnegative=True)
    load = cycle(rate=bind * adaptor * client, per_cycle=[move(1, client, presented), spend(1, adaptor)])
    escape = cycle(rate=off * presented, per_cycle=[move(1, presented, client), form(1, adaptor)])
    handoff = cycle(rate=transfer * presented * machine,
                    per_cycle=[move(1, presented, engaged), spend(1, machine), form(1, adaptor)],
                    publish_extent=True)


adaptor = cell.stock(cytosol, "available_znhit2", U)
presented = cell.stock(cytosol, "znhit2_prpf8_eftud2_sets", U)
parts: tuple[Component, ...] = (
    ZnhitPresentation(adaptor=adaptor, client=u5_sets, presented=presented, machine=paqosome, engaged=u5_bound),
    Access(pool=u5_sets).named("u5_znhit2_choice"),
    Access(pool=presented).named("znhit2_handoff"),
    Access(pool=adaptor).named("znhit2_access"),
    synthesis(adaptor, 0 * U/T, source="Optional cytoplasmic ZNHIT2 pulse."),
    degradation(adaptor, 0.05/T, source="Assume 20 T mean free lifetime."),
)
start: dict[Stock, Quantity] = {adaptor: 0 * U, presented: 0 * U}
