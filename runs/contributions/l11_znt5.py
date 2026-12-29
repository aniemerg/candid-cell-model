"""Add exchangeable Golgi protons and an optional apo-TNAP site pulse.

Compare lysosomal zinc storage and TMEM165 transport with ZnT5/6 off.
Count two Zn per mature TNAP catalytic subunit and one per free luminal
unit. Include retired subunits outside the zinc balance after loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_tmem165 import protons
from runs.contributions.l10_mct1 import h_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiZinc(Component):
    source = (
        "Q8TAD4 RHEA:72627. PMID 19759014 supports human ZnT5/6 pairs "
        "in the early secretory pathway. PMID 11904301 ZnT5 transport "
        "assay Km 0.25 micromolar and Vmax 15 nmol/min/mg. Assume 0.25 U "
        "accessible midpoint matching the initial tracer, without assigning "
        "a specific activity to the heterodimer. Take 0.5/T maximum per "
        "pair at 2 U acid, yielding 0.25 U/T at starting zinc. Assume "
        "two Zn per TNAP active site with Mg buffered, 1 T loading at "
        "unit zinc and no reopening over this pulse."
    )
    carrier: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    exchange = parameter(0.25 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    transport = cycle(rate=exchange * carrier * acid * zinc / (zinc + 0.25 * U),
                      per_cycle=[move(1, zinc, lumen), move(2, acid, cyt)], publish_extent=True)
    metalate = cycle(rate=loading * apo * lumen * lumen,
                     per_cycle=[move(1, apo, mature), spend(2, lumen)], publish_extent=True)


carrier = cell.stock(cytosol, "golgi_znt5_znt6", U)
lumen = cell.stock(cytosol, "golgi_zinc", U)
apo = cell.stock(cytosol, "golgi_apo_tnap_sites", U)
mature = cell.stock(cytosol, "golgi_holo_tnap_sites", U)
route = GolgiZinc(carrier=carrier, zinc=mobile, lumen=lumen, acid=protons, cyt=h_in, apo=apo, mature=mature)
supply = synthesis(carrier, 0.1 * U / T, source="Effective heterodimer assembly at unit supply.")
loss = degradation(carrier, 0.1 / T, source="Borrow ZnT4 10 T lifetime.")
retire = degradation(mature, 0.05 / T, source="Illustrative 20 T lifetime after metalation.")
# Luminal zinc is spent by the TNAP metalation above, by the ZIP13
# return route of l11_zip13 and by CA IV metalation in l08b_ca4_zinc.
# Those simultaneous draws were unbounded, so its one allocation
# policy belongs here with the declaration.
parts: tuple[Component, ...] = (route, supply, loss, retire,
                               Access(pool=lumen).named("golgi_zinc_access"))
start: dict[Stock, Quantity] = {carrier: 1 * U, lumen: 0 * U, apo: 0 * U, mature: 0 * U}
