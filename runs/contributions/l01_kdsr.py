"""ER-facing KDSR and ceramide synthase share cytosolic NADPH and palmitoyl-CoA.

Add keto base to compare acylation and CPT1 entry. The initial base is
conserved across keto, reduced and N-acylated forms. Retain the saturated
product until a desaturase acts, separate from l12_osbp ceramide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SphingoidReduction(Component):
    source = (
        "Q06136 row 372877 IDA and RHEA:22640. PMC6779703 Fig 7 "
        "cell-free tracer measurements support reduction before acylation. "
        "Choose NADPH, implicit proton, one reduction/T per KDSR at "
        "unit inputs as in l05_spr. No fitted cofactor preference."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * donor * keto,
                   per_cycle=[spend(1, donor), spend(1, keto), form(1, spent), form(1, base)],
                   publish_extent=True)


class SphinganineAcylation(Component):
    source = (
        "PMC6779703, follow only C16 acyl transfer through pooled ER "
        "synthases. Assume acylation as fast as reduction at unit pools "
        "and twice that nominal capacity for joint access with CPT1."
    )
    enzyme: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(rate=activity * enzyme * base * acyl,
                    per_cycle=[spend(1, base), spend(1, acyl), form(1, coa), form(1, lipid)],
                    publish_extent=True)


kdsr = cell.stock(cytosol, "er_kdsr_active", U)
cers = cell.stock(cytosol, "er_c16_cers_active", U)
keto = cell.stock(cytosol, "er_3_ketosphinganine", U)
base = cell.stock(cytosol, "er_sphinganine", U)
lipid = cell.stock(cytosol, "er_c16_dihydroceramide", U)
reduction = SphingoidReduction(enzyme=kdsr, keto=keto, base=base, donor=nadph, spent=nadp)
acylation = SphinganineAcylation(enzyme=cers, base=base, acyl=acyl_c, coa=coa, lipid=lipid)
parts: tuple[Component, ...] = (
    reduction, acylation,
    # One policy for the ER dihydroceramide, desaturated by DEGS1 and
    # DEGS2 and now also taken by SAMD8 (l06_samd8).
    Access(pool=lipid).named("er_c16_dihydroceramide_access"),
    *(rule for catalyst in (kdsr, cers) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {kdsr: 1 * U, cers: 1 * U, keto: 0 * U, base: 0 * U, lipid: 0 * U}
