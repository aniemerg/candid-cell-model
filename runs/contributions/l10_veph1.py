"""Q14D04. Compare RBPMS-dependent nuclear delivery at matched
receptor input. Include VEPH1-associated forms in active TGFBR1
totals and retained SMAD2 as one dual-marked substrate until release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgfbr1 import active, path, smad2, mono, dual, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmadRetention(Component):
    source = (
        "PMID 26039994 human cell lines: VEPH1 associates with TGFBR1 "
        "and impedes activated SMAD2 release. Assume one membrane "
        "adaptor per receptor, 1/(U T) capture and 0.5/T dissociation. "
        "Retain catalytic rates of both SMAD2 marks, resolve residence "
        "only after the second transfer. Assume 5 T retention, then "
        "release to SMAD4 without another ATP charge. Bound receptor "
        "protected from loss during this pulse."
    )
    regulator: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    assemble = cycle(rate=binding * regulator * receptor,
                     per_cycle=[move(1, receptor, pair), spend(1, regulator)])
    dissociate = cycle(rate=off * pair, per_cycle=[move(1, pair, receptor), form(1, regulator)])
    first = cycle(rate=path.activity * pair * substrate * atp,
                  per_cycle=[move(1, substrate, mono), move(1, atp, adp)])
    second = cycle(rate=path.activity * pair * mono * atp,
                   per_cycle=[move(1, pair, retained), spend(1, mono), move(1, atp, adp)])
    handoff = cycle(rate=release * retained,
                    per_cycle=[move(1, retained, pair), form(1, dual)], publish_extent=True)


free, pair, retained = (
    cell.stock(cytosol, name, U) for name in
    ("membrane_veph1", "veph1_tgfbr1", "veph1_tgfbr1_dual_p_smad2")
)
parts: tuple[Component, ...] = (
    SmadRetention(regulator=free, receptor=active, pair=pair, retained=retained, substrate=smad2,
                  mono=mono, dual=dual, atp=atp_c, adp=adp_c),
    Access(pool=pair).named("veph1_receptor_access"),
    Access(pool=mono).named("mono_p_smad2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, retained)}
