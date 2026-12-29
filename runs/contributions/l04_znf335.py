"""PMID 18180299. Human cell data support NIF-1-dependent CCR4
coactivation and retinoid-responsive HOXA1 expression. Model only the
extra output, assuming a mobile free CNOT6 fraction can enter and
leave the nucleus quickly. One ZNF335 and one CNOT6 per effective
coactivator unit. Assume NCOA6 available. No direct receptor binding
by CNOT6 or deadenylation by this nuclear fraction.

Use a trace developmental site pulse (0.001 U, from the existing
background locus share). Match ligand midpoint to ALDH1A3, assuming
rapid exchange with the accessible retinoate pool. Compare equal
positive ligand and free CNOT6 with or without ZNF335 for VAPA tail
processing and HOXA1:PBX1. Count occupied among both factors and
sites. Retain receptor at this site through release of coactivators.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_rxra as rar, l04_cnot6 as nuclease, l04_hoxa1 as target
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a3 import acid
from runs.nuclear_inventory import cell, nucleus


class Hoxa1Coactivation(Component):
    source = "Borrow RARB2 unit encounter and 2 T release, assuming ligand half response at 0.1 U."
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activate = cycle(rate=capture * receptor * pair * ligand / (0.1 * U + ligand),
                     per_cycle=[move(1, receptor, active), spend(1, pair)])
    reset = cycle(rate=release * active, per_cycle=[move(1, active, receptor), form(1, pair)])


free, pair, vacant, bound, active = (
    cell.stock(nucleus, key, U) for key in (
        "available_znf335", "znf335_cnot6", "hoxa1_rare", "hoxa1_rar_rxr", "hoxa1_rare_coactivated",
    )
)
parts: tuple[Component, ...] = (
    # Include rapid nuclear transit in 1 T unit capture and 2 T bound residence.
    CapPartner(cap=free, partner=nuclease.enzyme, occupied=pair,
               association=1 / (U * T)).named("znf335_cnot6_capture"),
    Access(pool=pair).named("znf335_cnot6_access"),
    Access(pool=bound).named("hoxa1_rar_access"),
    rar.ReceptorBinding(free=rar.receptor, vacant=vacant, bound=bound,
                        opened=rar.ac.opened, closed=rar.ac.closed).named("hoxa1_rare_binding"),
    Hoxa1Coactivation(receptor=bound, ligand=acid, pair=pair, active=active),
    # Pool processing and export into cytosolic arrival as for MNT.
    rar.mnt.MNTTemplate(productive=rar.ac.productive, actb=rar.tx.actb_available,
                        aldh2=rar.tx.aldh2_available, available=active,
                        message=target.message).named("hoxa1_induced"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, vacant, bound, active)}
