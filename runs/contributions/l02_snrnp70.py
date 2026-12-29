"""P08621/Q8TEQ6. PMC4834709 supports U1-70K delivery of pre-U1
to SMN independently of Gemin5. Resolve parallel presentation,
not a binary Gemin5:70K complex. Replace l01_smn delivery.completion
with zero for this comparison. Its maturation/import step still runs.

At fixed exported U1 vary 70K and compare Gemin5 left for U2 and U4.
One exported RNA and one complete SMN-bound Sm complement per
assembly. Return Gemin5, retain 70K in U1 on the 70K route. Later
70K recruitment on the Gemin5 arm remains implicit. Count retained
70K by assembly extent, separate from the l04_clk1 nuclear pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_smn as base
from runs.contributions.l04_ddx20 import gemin5
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class U1PresentationChoice(Component):
    source = (
        "Assume equal 1 T unit encounters to isolate availability, "
        "2 T escape and one ATP per assembly as for pooled U1. "
        "Account for phosphate without assigning a specific ATPase."
    )
    rna: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    direct: Stock = reads_amount(U)
    indirect: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    smn: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    bridge = cycle(rate=bind * rna * protein, per_cycle=[move(1, rna, direct), spend(1, protein)])
    load = cycle(rate=bind * rna * carrier, per_cycle=[move(1, rna, indirect), spend(1, carrier)])
    abort = cycle(rate=off * direct, per_cycle=[move(1, direct, rna), form(1, protein)])
    escape = cycle(rate=off * indirect, per_cycle=[move(1, indirect, rna), form(1, carrier)])
    retain = cycle(rate=assembly * direct * loaded * atp,
                   per_cycle=[move(1, direct, product), move(1, loaded, smn),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)
    recycle = cycle(rate=assembly * indirect * loaded * atp,
                    per_cycle=[move(1, indirect, product), move(1, loaded, smn), form(1, carrier),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


protein, direct, indirect = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cytosolic_snrnp70", "snrnp70_pre_u1", "gemin5_pre_u1",
))
parts: tuple[Component, ...] = (
    U1PresentationChoice(rna=base.rna, protein=protein, carrier=gemin5, direct=direct, indirect=indirect,
                         loaded=base.loaded, smn=base.smn, product=base.particle, atp=base.atp_c,
                         adp=base.adp_c, pi=phosphate_c),
    *(Access(pool=pool).named("pre_u1_" + name) for name, pool in (
        ("choice", base.rna), ("direct", direct), ("indirect", indirect), ("snrnp70", protein),
    )),
    synthesis(protein, 0 * U/T, source="Optional cytoplasmic U1-70K input."),
    degradation(protein, 0.05/T, source="Assume free 20 T lifetime before capture."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
