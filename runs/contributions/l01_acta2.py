"""Smooth muscle cortical ACTA2 cycling competes for mobile cofilin.

Compare ACTB disassembly and TESK1 access across ADP-ACTA2 inputs.
This optional dynamic cohort excludes tropomyosin-protected contractile
filaments. Count one actin and one bound nucleotide in each state and
one cofilin during disassembly. Do not add a second myosin ATPase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tesk1 import cofilin
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalCycle(Component):
    source = (
        "P62736 RHEA:13065. PMID 26153420 supports wild-type smooth "
        "muscle actin filament growth and cofilin sensitivity outside "
        "tropomyosin protection. Assume mobile cofilin-1 and one exposed "
        "ADP subunit per encounter. Lump severing, end loss and cofilin "
        "return into a 1 T step. Borrow l12_actg1 exchange, 0.6/T growth "
        "and 1/T postassembly hydrolysis. Buffer water, Mg and protons."
    )
    monomer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    young: Stock = reads_amount(U)
    aged: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    growth = parameter(0.6 / T, nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    reload = cycle(rate=exchange * monomer * atp,
                   per_cycle=[move(1, monomer, loaded), move(1, atp, adp)])
    extend = flow(source=loaded, target=young, rate=growth * loaded)
    age = cycle(rate=hydrolysis * young,
                per_cycle=[move(1, young, aged), form(1, pi)], publish_extent=True)
    engage = cycle(rate=capture * aged * regulator,
                   per_cycle=[move(1, aged, occupied), spend(1, regulator)])
    disassemble = cycle(rate=release * occupied,
                        per_cycle=[move(1, occupied, monomer), form(1, regulator)], publish_extent=True)


monomer, loaded, young, aged, held = (
    cell.stock(cytosol, "acta2_" + name, U)
    for name in ("adp_monomer", "atp_monomer", "atp_polymer", "adp_polymer", "cofilin1_bound")
)
route = CorticalCycle(monomer=monomer, loaded=loaded, young=young, aged=aged, occupied=held,
                      regulator=cofilin, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (monomer, loaded, young, aged, held)}
