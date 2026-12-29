"""Produce cm5U-bearing tRNA for later processing in the cytosol.

R03 Q9H9T3 GO:0106261 (IEA/ISS), RHEA:61020. Mechanistic Elp3 work
(doi:10.1038/s41467-026-73699-5) supports coupling acetyl donor use to
radical SAM chemistry. Count methionine and deoxyadenosine, not SAH.
Water, protons, reducing power and Fe-S loading are implicit. Assume
rapid nucleocytosolic SAM equilibration. One eligible site per supplied
tRNA, a small closed cohort distinct from initiator and G34 substrates.
At 4 U SAM, 1 U acetyl-CoA and 0.25 U active Elongator, assume a 1/T
hazard before competition. Complex renewal is tenfold slower.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l01_naa80 as acetyl, l07_kmt2a as pool
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Elongator(Component):
    source = "Q9H9T3. Effective encounter law for ELP3 in assembled Elongator."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    adenosine: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * enzyme * substrate * sam * donor,
        per_cycle=[
            spend(1, substrate), spend(1, sam), spend(1, donor), form(1, modified),
            form(1, coa), form(1, met), form(1, adenosine),
        ],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_elongator", U)
uridine = cell.stock(cytosol, "elongator_u34_trna", U)
cm5u = cell.stock(cytosol, "cm5u_trna", U)
met = cell.stock(cytosol, "elp3_released_methionine", U)
deoxy = cell.stock(cytosol, "elp3_deoxyadenosine", U)
reaction = Elongator(
    enzyme=active, substrate=uridine, modified=cm5u, sam=pool.sam,
    donor=acetyl.donor, coa=acetyl.coa, met=met, adenosine=deoxy,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.025 * U / T, source="Assumed supply of mature cytosolic Elongator."),
    degradation(active, 0.1 / T, source="Assumed first-order complex retirement."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, uridine: 0.1 * U, cm5u: 0 * U, met: 0 * U, deoxy: 0 * U}
