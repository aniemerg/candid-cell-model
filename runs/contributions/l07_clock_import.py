"""Couple cytosolic CLOCK entry to the availability of BMAL1.

R-HSA-9920665. PMID 16980631 supports BMAL1 shuttling and dependence
of CLOCK localization on BMAL1 in mammalian cells. Select the S90
and T451/T461 cohort already charged by CK2 and CDK5. Do not require
those modifications for all cellular import. Pool transport receptors
and Ran cycling into first-order passage.

At fixed incoming CLOCK vary competing nuclear NPAS2. Binding BMAL1
there reduces its return for CLOCK capture, delaying DBP recruitment.
Count one of each chain and all three phosphates in each dimer on both
sides. No new protein supply or phosphate transfer. Nuclear monomer
pairing remains available following dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_arntl import ClockPairing, arntl, clock_bmal1, phospho
from runs.contributions.l07_clock_rore import competent
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ClockEntry(Component):
    source = (
        "Assume 1 T transit for both cargoes on the nuclear pairing "
        "scale and a 2 T mean nuclear free BMAL1 residence before return."
    )
    soluble: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=soluble, target=nuclear, rate=arrival * soluble)
    shuttle = flow(source=nuclear, target=soluble, rate=exit_rate * nuclear)
    import_pair = flow(source=paired, target=delivered, rate=arrival * paired, publish_total=True)


pair = cell.stock(cytosol, "s90_bmal1_t451_t461_clock", U)
parts: tuple[Component, ...] = (
    ClockPairing(clock=competent, arntl=phospho, pair=pair).named("cytosolic_clock_pairing"),
    RemodelerAccess(pool=phospho).named("s90_bmal1_access"),
    ClockEntry(soluble=phospho, nuclear=arntl, paired=pair, delivered=clock_bmal1),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
