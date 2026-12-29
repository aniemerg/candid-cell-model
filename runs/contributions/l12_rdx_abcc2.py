"""P35241. PMID 12068294, mouse canalicular radixin and Mrp2
retention. PMID 17825285 supports apical targeting in human intestinal
cells. Transfer rat biliary T4-glucuronide dependence on Mrp2 (PMID
19211616) to a conditional human hepatocyte. Assume rapid access to
the ER conjugation product. Do not infer whole-body hormone clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_thyroxine import product
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_radixin import tether
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CanalicularRetention(Component):
    source = (
        "Assume one transporter per actin-linked radixin and only "
        "retained transporters active. Borrow NHERF1 capture 1/(U T) "
        "and 2 T residence, treating occupancy as exclusive. Assume "
        "one ATP budget per exported conjugate and 1/T per pump at "
        "unit substrates. Ignore backflux during this pulse."
    )
    mobile: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=capture * site * mobile,
                 per_cycle=[move(1, mobile, active), spend(1, site)])
    detach = cycle(rate=release * active, per_cycle=[move(1, active, mobile), form(1, site)])
    export = cycle(rate=activity * active * substrate * atp,
                   per_cycle=[move(1, substrate, bile), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


mobile = cell.stock(cytosol, "available_apical_abcc2", U)
active = cell.stock(cytosol, "canalicular_rdx_abcc2", U)
bile = cell.stock(cytosol, "bile_thyroxine_glucuronide", U)
parts: tuple[Component, ...] = (
    Access(pool=mobile).named("mobile_abcc2_access"),
    CanalicularRetention(mobile=mobile, site=tether, active=active, substrate=product,
                         bile=bile, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(mobile, 0 * U / T, source="Conditional canalicular pulse."),
    degradation(mobile, 0.1 / T, source="Borrow SLC17A4 lifetime for mobile transporter."),
)
# Vary radixin at equal conjugation. Include bile in the T4 balance
# and active in ACTB, PIP2, phosphoradixin and ABCC2 inventories.
start: dict[Stock, Quantity] = {mobile: 0 * U, active: 0 * U, bile: 0 * U}
