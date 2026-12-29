"""Optional DPF3B-containing muscle BAF cohort.

CPX-1227 is inferred (ECO:0005547). Lange et al., Genes Dev 2008,
PMC2532927, link DPF3 to muscle development and report DPF3b peptide
binding including H3K9ac and H4K16ac. These findings do not establish
the complete ACTL6B–ARID1B–SMARCA2 assembly in a given muscle cell.
Supply both ACTL6B and muscle partners to explore that conditional
case. The default omits both added cohorts. One unit per functional
set leaves (0) stoichiometry unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_h4, l07_pbaf as baf, l07_saga
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class MuscleAssembly(Component):
    source = "CPX-1227. Lump assembly into one encounter at the PBAF scale at 1 U SMARCA2."
    motor: Stock = reads_amount(U)
    actin_like: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=association * motor * actin_like * complement,
        per_cycle=[spend(1, motor), spend(1, actin_like), spend(1, complement), form(1, assembled)],
    )
    disassemble = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(1, motor), form(1, actin_like), form(1, complement)],
    )


class MuscleOpening(Component):
    source = (
        "PMC2532927. Assume dilute DPF3 targeting with equal reader weights and "
        "PBAF-scale opening at 1 U total marks. No binding consumes a mark."
    )
    enzyme: Stock = reads_amount(U)
    k9: Stock = reads_amount(U)
    k16: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * U * T), nonnegative=True)
    remodel = cycle(
        rate=activity * enzyme * (k9 + k16) * closed * atp,
        per_cycle=[spend(1, closed), spend(1, atp), form(1, opened), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


complement = cell.stock(nucleus, "dpf3b_arid1b_muscle_partners", U)
muscle = cell.stock(nucleus, "muscle_smarca2_baf", U)
start: dict[Stock, Quantity] = {complement: 0 * U, muscle: 0 * U}
assembly = MuscleAssembly(
    motor=baf.smarca2, actin_like=baf.actl6b, complement=complement, assembled=muscle,
)
opening = MuscleOpening(
    enzyme=muscle, k9=l07_saga.k9_ac, k16=l07_h4.h4k16_ac, closed=ac.closed,
    opened=ac.opened, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (assembly, opening)
