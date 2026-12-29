"""HSP90α-dependent SMYD2 activity shares the K4 methylation cycle.

Q9NRG4 RHEA:60260. PMID 18065756 reports HSP90α enhancement of H3K4
activity in vitro. Resolve only this dependent fraction. Assume one
empty HSP90AA1 dimer and one SMYD2 form a nuclear competent unit.
Borrow rapid exchange of free chaperone across the nuclear boundary.
No client folding ATPase cycle inferred from cofactor recruitment.

Compare equal HSP90 supply with and without SMYD2. One complex removes
one dimer from FKBP8 assembly. Each transfer costs one SAM. Three
successive transfers provide me3 to KDM5C, while me2 remains available
for SAGA recruitment. Do not assume PRDM7 substrate preferences.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import me0, me1, me2, sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.contributions.l12_fkbp8 import empty
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class SMYD2Association(BAF45Binding):
    source = "PMID 18065756. Assume 1/(U T) capture and 2 T residence including nuclear exchange."


class AssistedMethylation(Component):
    source = "Q9NRG4. Assume 1 U half responses and equal 0.5/T limiting turnover across forms."
    enzyme: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + zero + mono + di) * (donor / (1 * U + donor))
    first = cycle(rate=_rate * zero, per_cycle=[move(1, zero, mono), move(1, donor, spent)])
    second = cycle(rate=_rate * mono, per_cycle=[move(1, mono, di), move(1, donor, spent)])
    third = cycle(rate=_rate * di, per_cycle=[move(1, di, tri), move(1, donor, spent)], publish_extent=True)


free = cell.stock(nucleus, "free_smyd2", U)
active = cell.stock(nucleus, "smyd2_hsp90aa1_dimer", U)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional nuclear input for HSP90-assisted activity."),
    degradation(free, 0.05 / T, source="Borrow KMT2A 20 T lifetime for free SMYD2."),
    RemodelerAccess(pool=free).named("smyd2_access"),
    SMYD2Association(scaffold=empty, partner=free, assembled=active),
    AssistedMethylation(enzyme=active, zero=me0, mono=me1, di=me2, tri=me3, donor=sam, spent=sah),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
