"""Q9H0M0, GO:0061630 row 675699 and Reactome R-HSA-9008076.

Jones et al. 2006, mouse evidence and human 293T abundance data,
support a HIVEP3-dependent RUNX2 route. Use an eligible cytosolic
RUNX2 pulse only. Count one active HECT ligase per assembly, with
three Ub equivalents supplied from the same precharged package pool
as FEM1A. Leave E2 identity and chain linkage unresolved. Each package
accounts for upstream E2 charging, with discharged E2 outside the pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RunxCapture(Component):
    source = (
        "Assume one HIVEP3 per recruited WWP1 and one RUNX2, "
        "irreversible over the transfer series. Borrow FEM1A unit "
        "encounter and release the two factors 1 T after completion."
    )
    enzyme: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * enzyme * adaptor * client,
                    per_cycle=[move(1, client, initial), spend(1, enzyme), spend(1, adaptor)])
    detach = cycle(rate=release * finished,
                   per_cycle=[move(1, finished, product), form(1, enzyme), form(1, adaptor)])


class HectTransfer(Component):
    source = (
        "Q9H0M0 HECT mechanism. One thioester per round. Assume unit "
        "loading as for l09_ube2d1 allocation and one-T transfer."
    )
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charging = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    load = cycle(rate=charging * substrate * donor,
                 per_cycle=[move(1, substrate, intermediate), spend(1, donor)])
    tag = cycle(rate=transfer * intermediate, per_cycle=[move(1, intermediate, product)],
                publish_extent=True)


active = cell.stock(cytosol, "active_wwp1", U)
adaptor = cell.stock(cytosol, "hivep3", U)
client = cell.stock(cytosol, "eligible_runx2", U)
tagged = cell.stock(cytosol, "tagged_runx2", U)
busy = cell.stock(cytosol, "proteasome_runx2", U)
products = cell.stock(cytosol, "runx2_peptide_equivalents", U)
stages = tuple(cell.stock(cytosol, f"wwp1_hivep3_runx2_ub_{i}", U) for i in range(4))
loaded = tuple(cell.stock(cytosol, f"ub_wwp1_hivep3_runx2_ub_{i}", U) for i in range(3))
assembly = RunxCapture(enzyme=active, adaptor=adaptor, client=client, initial=stages[0],
                       finished=stages[-1], product=tagged)
steps = tuple(
    HectTransfer(substrate=stages[i], donor=donor, intermediate=loaded[i],
                 product=stages[i + 1]).named(f"wwp1_transfer_{i+1}")
    for i in range(3)
)
parts: tuple[Component, ...] = (
    assembly, *steps, Access(pool=active).named("wwp1_access"),
    synthesis(active, 0.025 * U / T, source="Assume balanced delivery at 0.25 U free."),
    degradation(active, 0.1 / T, source="Assume 10 T free lifetime with protection in complexes."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_runx2"),
    Process(bound=busy, free=free, products=products).named("process_runx2"),
)
# Vary closed adaptor and client pulses. Count every stage and loaded
# state in each partner balance. Busy withholds a shared proteasome.
start: dict[Stock, Quantity] = {active: 0.25 * U, **{
    s: 0 * U for s in (adaptor, client, tagged, busy, products, *stages, *loaded)
}}
