"""R-HSA-264678. LCAT binds nascent discoidal HDL and matures it.

PMID 9829992 (Adimoolam 1998, purified human LCAT): wild type LCAT
binds reconstituted HDL with Kd 2.3e-7 M by calorimetry and surface
plasmon resonance, and a mutant that still binds can fail because
activation by apoA-I is lost. P04180, EC 2.3.1.43: LCAT moves the
sn-2 acyl chain of phosphatidylcholine to cholesterol, giving a
cholesteryl ester and a 1-acyl lysophosphatidylcholine.

The nascent particles of l04_apoa1_ppara and the cholesterol-rich
ones of l08_nascent_hdl had no later use. Free outside LCAT binds
either particle reversibly. The bound enzyme then esterifies one
cholesterol with the particle's phosphatidylcholine and leaves.
Free LCAT is the partner that limits the step, and both particle
kinds compete for it. Nascent particles are also wanted by ABCG1
and ABCG4 enrichment, so LCAT and enrichment draw the same pool.

The next use of the product is where this connects. The matured
particle joins offered HDL of l08_ildr1, which SR-BI, PLTP, CETP,
ABCG1 and ABCG4 already use. Its ester joins HDL cholesteryl oleate
of l10_cetp, the pool that CETP and SR-BI selective uptake draw.
The lysophosphatidylcholine joins outside LPC palmitate, the
MFSD2A substrate of l12_mfsd2a. A cholesterol-rich particle keeps
its second cholesterol, which joins the HDL free cholesterol
tracer of l06_abcg4.

One esterification per particle unit stands for the many that
build a core, and fusion of discs is not resolved. The acyl donor
is read as 1-palmitoyl-2-oleoyl phosphatidylcholine to match the
existing oleate ester and palmitate LPC labels. LCAT is an
optional secreted cohort, zero by default. Zero is a default, not
a measurement. All particles here carry apoA-I, so activation is
not a separate state.

Compare offered HDL, HDL ester and SR-BI ester uptake at equal
ABCA1 lipidation across LCAT supply. Count LCAT in free and both
bound forms. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_apoa1_ppara import loaded as nascent
from runs.contributions.l06_abcg4 import cargo as hdl_free_cholesterol
from runs.contributions.l08_ildr1 import hdl
from runs.contributions.l08_nascent_hdl import rich
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cetp import ester as hdl_ester
from runs.contributions.l12_mfsd2a import outer as outside_lpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NascentMaturation(Component):
    source = (
        "PMID 9829992 for reversible binding, Kd 2.3e-7 M, not "
        "mapped to U. Borrow the 1/(U T) HDL docking scale and a "
        "0.5/T release. Assume 1/T esterification per bound enzyme. "
        "One phosphatidylcholine and one cholesterol in, one "
        "cholesteryl ester and one lysophosphatidylcholine out. The "
        "enzyme is released unchanged with the matured particle."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    matured: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    catalytic = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * particle,
                 per_cycle=[spend(1, enzyme), spend(1, particle), form(1, held)])
    unbind = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, enzyme), form(1, particle)])
    esterify = cycle(rate=catalytic * held,
                     per_cycle=[spend(1, held), form(1, enzyme), form(1, matured),
                                form(1, ester), form(1, lyso)],
                     publish_extent=True)


class RichMaturation(Component):
    source = (
        "Same binding and chemistry as NascentMaturation. The "
        "particle carries two cholesterol and one "
        "phosphatidylcholine, so one cholesterol is esterified and "
        "the other stays on the matured particle as free cholesterol."
    )
    enzyme: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    matured: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    catalytic = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * enzyme * particle,
                 per_cycle=[spend(1, enzyme), spend(1, particle), form(1, held)])
    unbind = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, enzyme), form(1, particle)])
    esterify = cycle(rate=catalytic * held,
                     per_cycle=[spend(1, held), form(1, enzyme), form(1, matured),
                                form(1, ester), form(1, lyso), form(1, spare)],
                     publish_extent=True)


enzyme = cell.stock(cytosol, "outside_free_lcat", U)
on_nascent = cell.stock(cytosol, "lcat_nascent_hdl", U)
on_rich = cell.stock(cytosol, "lcat_cholesterol_rich_nascent_hdl", U)
parts: tuple[Component, ...] = (
    NascentMaturation(enzyme=enzyme, particle=nascent, held=on_nascent, matured=hdl,
                      ester=hdl_ester, lyso=outside_lpc).named("l08_lcat_nascent_hdl"),
    RichMaturation(enzyme=enzyme, particle=rich, held=on_rich, matured=hdl, ester=hdl_ester,
                   lyso=outside_lpc, spare=hdl_free_cholesterol).named("l08_lcat_rich_nascent_hdl"),
    Access(pool=enzyme).named("l08_free_lcat_access"),
    synthesis(enzyme, 0 * U / T, source="Optional secreted LCAT arrival. Zero is a default."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T clearance of free LCAT. Bound enzyme protected."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, on_nascent: 0 * U, on_rich: 0 * U}
