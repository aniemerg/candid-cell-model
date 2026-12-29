"""Renal D-alanine turnover. Human-GEM MAR07646 names SLC36A1.
Keep PAT1 at its existing surface location and use a separate effective
peroxisomal passage. Compare AGXT substrate and catalase flux with
fixed external D-alanine. Count one C3 and one N through each step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome, oxygen, peroxide
from runs.contributions.l05_ddo import ammonium
from runs.contributions.l08_asc1_ser import d_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_agxt import pyruvate
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalDAlanine(Component):
    source = (
        "Human DAO P14920, apparent D-alanine Km 0.9 mM. Assume "
        "1 mM/U and borrow DDO oxygen dependence and 1/T scale. "
        "FAD retained and water buffered. Assume small solute passage "
        "as for l12_agxt alanine, symmetric 0.1/T with pore abundance "
        "and area implicit, no stereoselection at the membrane."
    )
    active: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    half = parameter(0.9 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    permeability = parameter(0.1 / T, nonnegative=True)
    entry = flow(source=cyt, target=local, rate=permeability * cyt, publish_total=True)
    exit_acid = flow(source=local, target=cyt, rate=permeability * local, publish_total=True)
    convert = cycle(rate=activity * active * oxygen * local / (half + local),
                    per_cycle=[move(1, local, product), move(1, oxygen, peroxide), form(1, nitrogen)],
                    publish_extent=True)


active = cell.stock(peroxisome, "active_fad_dao", U)
local = cell.stock(peroxisome, "d_alanine", U)
parts: tuple[Component, ...] = (
    RenalDAlanine(active=active, cyt=d_in, local=local, product=pyruvate, nitrogen=ammonium,
                  oxygen=oxygen, peroxide=peroxide),
    Access(pool=local).named("peroxisomal_d_alanine_access"),
    Access(pool=d_in).named("cytosolic_d_alanine_access"),
    synthesis(active, 0 * U / T, source="Optional renal pulse only."),
    degradation(active, 0.05 / T, source="Borrow peroxisomal HSD17B4 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, local: 0 * U}
