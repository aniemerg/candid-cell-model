"""Vary free FCHSD2 at fixed AP2 pits, ITSN1-L and SNX9.

Compare CDC42 exchange and Arp2/3 recruitment. Count all three
complexes in FCHSD2, intersectin and competent AP2 pit balances.
The last two hold an additional PIP2 beside the EPN3 anchor, and
the final state holds one N-WASP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import destinations, l01_arp
from runs.contributions.l01_itsn1 import free as intersectin
from runs.contributions.l01_snx9 import PitBranchRecruitment, PitRecruitment, wasl
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l09_epsin_egfr import competent
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FlatBarBinding(Component):
    source = (
        "R-HSA-8867754 BAR recruitment stage. Select a distinct "
        "F-BAR route supported by PMID 29887380, FCHSD2 recruitment "
        "via intersectin at mammalian clathrin pits. Assume one "
        "preassembled FCHSD2 oligomer, one available ITSN1-L and "
        "one EPN3-AP2 pit per unit. Assume exclusion of direct ITSN1 "
        "exchange while committed. Borrow SNX9 unit recruitment, "
        "2 T residence and 2/T access. Stable scaffold during pulse."
    )
    free: Stock = reads_amount(U)
    itsn: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(complex, capacity=limit * complex, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * free * itsn * pit,
                 per_cycle=[move(1, pit, complex), spend(1, free), spend(1, itsn)], publish_extent=True)
    detach = cycle(rate=release * complex,
                   per_cycle=[move(1, complex, pit), form(1, free), form(1, itsn)])


class FlatBarActivation(PitRecruitment):
    source = (
        "PMID 29887380 PIP2-dependent N-WASP recruitment around pits. "
        "Borrow SNX9 single effective lipid and regulator stoichiometry, "
        "1 T unit encounters, 2 T residence and reverse release."
    )


free, complex_pool, docked, active = (
    cell.stock(cytosol, name, U) for name in
    ("free_fchsd2_oligomer", "pit_itsn1_fchsd2", "pit_itsn1_fchsd2_pip2", "pit_itsn1_fchsd2_pip2_wasl")
)
parts: tuple[Component, ...] = (
    FlatBarBinding(free=free, itsn=intersectin, pit=competent, complex=complex_pool),
    FlatBarActivation(adaptor=complex_pool, lipid=pip2, docked=docked, regulator=wasl, active=active),
    PitBranchRecruitment(exposed=active, filament=destinations.filament,
                         free=l01_arp.free, bound=l01_arp.bound).named("fchsd2_branch_recruitment"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, complex_pool, docked, active)}
