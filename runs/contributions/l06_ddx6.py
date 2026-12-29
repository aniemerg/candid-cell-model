"""Optional de novo storage alongside preformed LSM14A sites.
Use shortened ACTB as a nonspecific inactive RNA tracer. Reversible
storage withholds this molecule from DIS3L and withholds 4E-T from
import. Return inactive RNA on dispersal without assuming reactivation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_lsm14a import carrier
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.translation import actb_inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class StorageAssembly(Component):
    source = (
        "Q8ND56, PMID 29510985 and PMC5291280. DDX6 ATPase and "
        "4E-T interaction support P-body assembly. Count one functional "
        "allotment each of DDX6, LSM14A and 4E-T per RNA, without "
        "assuming a fixed molecular trimer. Assume one effective ATP "
        "per entry and full shielding until release. Borrow l06_lsm14a "
        "unit-input encounter rates and 2 T residence."
    )
    helicase: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    entry = parameter(1 / (U * U * U * T), nonnegative=True)
    bind = cycle(rate=encounter * helicase * transporter,
                 per_cycle=[move(1, helicase, docked), spend(1, transporter)])
    detach = cycle(rate=release * docked, per_cycle=[move(1, docked, helicase), form(1, transporter)])
    store = cycle(rate=entry * docked * message * scaffold * atp,
                  per_cycle=[move(1, message, stored), spend(1, docked), spend(1, scaffold),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    disperse = cycle(rate=release * stored,
                     per_cycle=[move(1, stored, message), form(1, scaffold), form(1, docked)])


active, scaffold, docked, stored = (
    cell.stock(cytosol, name, U) for name in ("active_ddx6", "free_lsm14a", "ddx6_4et", "stored_actb_ddx6_4et_lsm14a")
)
parts: tuple[Component, ...] = (
    StorageAssembly(helicase=active, transporter=carrier, docked=docked, scaffold=scaffold,
                    message=actb_inactive, stored=stored, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=docked).named("ddx6_4et_access"),
    *(rule for s, name in ((active, "ddx6"), (scaffold, "lsm14a")) for rule in (
        Access(pool=s).named(name + "_free_access"),
        synthesis(s, 0 * U / T, source="Optional cytosolic pulse for de novo assembly."),
        degradation(s, 0.05 / T, source="Assume slow free loss over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, scaffold, docked, stored)}
